"""选择有证据的 3′ 接头；不推断建库类型、5′ 结构或 UMI，不实现剪切算法。"""
from collections import Counter
import csv
import gzip
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile

# 保守的工程阈值，不是生物学通用标准；正式剪切覆盖全部 reads。
SAMPLE_READS = 200_000
MIN_MATCH = 16
MIN_HITS = 20
MIN_FRACTION = 0.001
MIN_PREFIXES = 10
MIN_INSERT = 15


def load_catalog(path):
    with path.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    catalog = {}
    for row in rows:
        name, sequence = row["name"], row["sequence"].upper()
        if (name in catalog or not re.fullmatch(r"[A-Za-z0-9_.-]+", name)
                or not re.fullmatch(r"[ACGT]{16,}", sequence) or not row["source"]):
            raise ValueError(f"接头目录条目无效：{name}")
        catalog[name] = sequence
    if not catalog:
        raise ValueError("接头目录为空")
    return catalog


def sequences(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            sequence, plus, quality = handle.readline().strip(), handle.readline(), handle.readline().strip()
            if not header.startswith("@") or not plus.startswith("+") or not sequence or len(sequence) != len(quality):
                raise ValueError(f"FASTQ 记录不完整：{path}")
            yield header, sequence.upper(), plus, quality


def position(sequence, adapter):
    """至少 16 nt 精确匹配，已有的接头后续碱基也需一致；允许 read 在接头中结束。"""
    start = sequence.find(adapter[:MIN_MATCH])
    while start >= 0:
        overlap = min(len(adapter), len(sequence) - start)
        if sequence[start:start + overlap] == adapter[:overlap]:
            return start
        start = sequence.find(adapter[:MIN_MATCH], start + 1)
    return -1


def evidence(counts, adapter):
    hits = inserts = short = 0
    prefixes = set()
    for sequence, count in counts.items():
        start = position(sequence, adapter)
        if start >= 0:
            hits += count
            if start >= MIN_INSERT:
                inserts += count
                if len(prefixes) < 100:
                    prefixes.add(sequence[:start])
            else:
                short += count
        elif any(sequence.startswith(adapter[offset:]) for offset in range(1, 5)
                 if len(adapter[offset:]) >= MIN_MATCH):
            # 缺少接头前几个碱基的技术读段只计入污染，不能支持正常插入边界。
            hits += count
            short += count
    total = sum(counts.values())
    return dict(total=total, hits=hits, insert_hits=inserts, short_hits=short,
                distinct_prefixes=len(prefixes), hit_percent=round(100 * hits / total, 5) if total else 0)


def supported(item):
    return (item["insert_hits"] >= max(MIN_HITS, math.ceil(item["total"] * MIN_FRACTION))
            and item["distinct_prefixes"] >= MIN_PREFIXES)


def choose(catalog, counts, proposed=""):
    stats = {name: evidence(counts, sequence) for name, sequence in catalog.items()}
    candidates = [name for name, item in stats.items() if supported(item)]
    # 两个不同的接头均有独立支持时不能靠丰度投票，避免混库或共享核心误判。
    if len(candidates) > 1:
        return "", "AMBIGUOUS", stats
    if len(candidates) == 1:
        name = candidates[0]
        sequence = catalog[name]
        # fastp 与目录明确不一致且也有结构支持，需人工核对边界。
        if (len(proposed) >= MIN_MATCH and not sequence.startswith(proposed) and not proposed.startswith(sequence)
                and supported(evidence(counts, proposed))):
            return "", "CONFLICT_WITH_FASTP", stats
        return sequence, f"CATALOG:{name}", stats
    if proposed:
        return "", "UNKNOWN_FASTP_CANDIDATE", stats
    if any(item["hits"] >= MIN_HITS for item in stats.values()):
        return "", "INSUFFICIENT_INSERT_EVIDENCE", stats
    return "", "NOT_DETECTED_NO_SIGNAL", stats


def identify(row, output, catalog, raw_review):
    sample, mode = row["sample"], row["adapter_3p"]
    if mode == "NONE":
        return dict(sequence="", decision="USER_NONE", sample=sample)
    if mode.startswith("PROFILE:"):
        name = mode.split(":", 1)[1]
        if name not in catalog:
            raise ValueError(f"未知接头方案：{name}")
        return dict(sequence=catalog[name], decision=mode, sample=sample)
    if mode != "AUTO":
        return dict(sequence=mode, decision="EXPLICIT", sample=sample)
    directory = output / "reports/adapter_selection"
    directory.mkdir(parents=True, exist_ok=True)
    counts = Counter()
    # 固定前 20 万条用于候选识别；局限是不能保证代表整库，因此另作全量残留扫描。
    with tempfile.TemporaryDirectory(prefix=f".{sample}.", dir=directory) as temporary:
        subset = Path(temporary) / "sample.fq"
        with subset.open("w") as handle:
            for index, (header, seq, plus, quality) in enumerate(sequences(Path(row["fastq"]))):
                if index == SAMPLE_READS:
                    break
                counts[seq] += 1
                handle.write(f"{header}{seq}\n{plus}{quality}\n")
        args = ["fastp", "--in1", str(subset), "--thread", "1", "--disable_trim_poly_g",
                "--json", str(directory / f"{sample}.probe.json"),
                "--html", str(directory / f"{sample}.probe.html")]
        with (directory / f"{sample}.probe.log").open("w") as handle:
            subprocess.run(args, stdout=handle, stderr=subprocess.STDOUT, check=True)
    data = json.loads((directory / f"{sample}.probe.json").read_text())
    proposed = data.get("adapter_cutting", {}).get("read1_adapter_sequence", "")
    if not re.fullmatch(r"[ACGT]{6,}", proposed):
        proposed = ""
    sequence, decision, stats = choose(catalog, counts, proposed)
    if decision == "NOT_DETECTED_NO_SIGNAL" and raw_review:
        decision = "UNRESOLVED_QC_SIGNAL"
    result = dict(sample=sample, sequence=sequence, decision=decision, fastp_candidate=proposed,
                  sampled_reads=sum(counts.values()), candidates=stats)
    (directory / f"{sample}.selection.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


def residuals(path, catalog, selected):
    """全量复查所有目录候选和选定接头；精确长匹配不等于证明短残片或错配已清零。"""
    adapters = dict(catalog)
    if selected and selected not in adapters.values():
        adapters["SELECTED"] = selected
    counts = Counter({name: 0 for name in adapters})
    total = 0
    for _, sequence, _, _ in sequences(path):
        total += 1
        for name, adapter in adapters.items():
            if len(adapter) >= MIN_MATCH and position(sequence, adapter) >= 0:
                counts[name] += 1
    limit = max(MIN_HITS, math.ceil(total * MIN_FRACTION))
    return dict(total=total, long_matches=dict(counts), limit=limit,
                failed=any(value >= limit for value in counts.values()))
