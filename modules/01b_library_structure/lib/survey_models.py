#!/usr/bin/env python3
"""通用结构模型：header UMI、接头后 inline UMI、5′技术碱基、长度分层与参考比对偏移。

这些是可配置的工程检测，不是试剂盒鉴定。不把 sRNA 的 plain/4N 阈值直接搬到 degradome。
"""
from __future__ import annotations
import math, re, shutil, subprocess, tempfile
from collections import Counter
from pathlib import Path

# 与 01b umi_in_header 同一组正则，避免两套口径。
HEADER_PATTERNS = [
    r"(?:^|\s)RX:Z:([ACGTN]+(?:[-+][ACGTN]+)?)",
    r"UMI[:=_-]([ACGTN]+(?:\+[ACGTN]+)?)",
    r"^\S*[_:]([ACGTN]{6,24}(?:\+[ACGTN]{6,24})?)(?=\s|$)",
]
_HEADER_RE = [re.compile(p) for p in HEADER_PATTERNS]

def shannon_entropy(counts):
    total = sum(counts)
    if total <= 0:
        return 0.0
    ent = 0.0
    for c in counts:
        if c:
            p = c / total
            ent -= p * math.log2(p)
    return ent

def normalized_base_entropy(bases):
    """按位置统计 A/C/G/T（忽略 N），再对位数取平均并除以 2（log2(4)）。"""
    if not bases:
        return 0.0, []
    length = len(bases[0])
    per = []
    for i in range(length):
        c = Counter(b[i] for b in bases if len(b) > i and b[i] in "ACGT")
        per.append(round(shannon_entropy([c[x] for x in "ACGT"]) / 2.0, 4))
    return (round(sum(per) / len(per), 4) if per else 0.0), per

def adapter_position(sequence, adapter, min_match=16):
    if len(adapter) < min_match:
        min_match = len(adapter)
    start = sequence.find(adapter[:min_match])
    while start >= 0:
        overlap = min(len(adapter), len(sequence) - start)
        if sequence[start:start + overlap] == adapter[:overlap]:
            return start
        start = sequence.find(adapter[:min_match], start + 1)
    return -1

def trim_adapter(sequence, adapter, min_match=16):
    pos = adapter_position(sequence, adapter, min_match)
    if pos < 0:
        return sequence, False, -1
    return sequence[:pos], True, pos

def header_umi_evidence(headers, min_fraction=0.9, min_length_consistency=0.95):
    umis, pattern_hits, example = [], [0] * len(_HEADER_RE), None
    for header in headers:
        found = None
        for i, pattern in enumerate(_HEADER_RE):
            m = pattern.search(header)
            if m:
                found = m.group(1)
                pattern_hits[i] += 1
                break
        if found:
            umis.append(found)
            example = example or header
    n = len(headers)
    frac = (len(umis) / n) if n else 0.0
    lengths = [len(u.replace("+", "").replace("-", "")) for u in umis]
    length_mode = Counter(lengths).most_common(1)[0][0] if lengths else None
    consistency = (lengths.count(length_mode) / len(lengths)) if lengths else 0.0
    return {
        "n": n,
        "header_umi_fraction": round(frac, 4),
        "umi_length_mode": length_mode,
        "umi_length_consistency": round(consistency, 4),
        "pattern_hits": dict(zip(HEADER_PATTERNS, pattern_hits)),
        "example_header": example,
        "distinct_umi_fraction": round(len(set(umis)) / len(umis), 4) if umis else 0.0,
        "thresholds": {"min_fraction": min_fraction, "min_length_consistency": min_length_consistency},
        "passed": bool(n and frac >= min_fraction and consistency >= min_length_consistency),
    }

def inline_umi_after_adapter(seqs, adapters, umi_lengths=(8, 10, 12), min_adapter_fraction=0.05,
                             min_complete=200, min_umi_entropy=0.9, min_match=16):
    """检查已知 3′ 接头之后是否还有固定长度、高熵的核酸（可能是 inline UMI）。

    若这些碱基位于接头之后，正式 3′ 剪切通常会一并去掉，不一定改变插入片段 5′ 起点。
    """
    results = []
    n = len(seqs)
    for name, adapter in adapters.items():
        hits = complete = 0
        by_k = {k: [] for k in umi_lengths}
        for seq in seqs:
            pos = adapter_position(seq, adapter, min_match)
            if pos < 0:
                continue
            hits += 1
            start = pos + len(adapter)
            if start < len(seq):
                complete += 1
                for k in umi_lengths:
                    if start + k <= len(seq):
                        by_k[k].append(seq[start:start + k])
        frac = hits / n if n else 0.0
        best = None
        for k, umis in by_k.items():
            mean_h, per = normalized_base_entropy(umis)
            item = {"k": k, "complete_umis": len(umis), "mean_entropy": mean_h, "position_entropy": per,
                    "distinct_fraction": round(len(set(umis)) / len(umis), 4) if umis else 0.0}
            if best is None or (item["complete_umis"], item["mean_entropy"]) > (best["complete_umis"], best["mean_entropy"]):
                best = item
        passed = bool(frac >= min_adapter_fraction and best and best["complete_umis"] >= min_complete
                      and best["mean_entropy"] >= min_umi_entropy)
        results.append({
            "adapter_name": name, "adapter": adapter, "adapter_hits": hits, "adapter_fraction": round(frac, 4),
            "reads_with_suffix": complete, "best": best, "passed": passed,
            "thresholds": {"min_adapter_fraction": min_adapter_fraction, "min_complete": min_complete,
                           "min_umi_entropy": min_umi_entropy},
        })
    any_passed = any(x["passed"] for x in results)
    return {"n": n, "candidates": results, "passed": any_passed}

def five_prime_composition(inserts, ks=(4, 6, 8), interior_offset=12):
    """比较插入片段 5′ k 位与内部 k 位的碱基熵。高熵本身不是 UMI 证据，只作支持项。"""
    items = []
    usable = [s for s in inserts if len(s) >= max(ks) + interior_offset]
    for k in ks:
        five = [s[:k] for s in usable]
        interior = [s[interior_offset:interior_offset + k] for s in usable if len(s) >= interior_offset + k]
        h5, per5 = normalized_base_entropy(five)
        hi, peri = normalized_base_entropy(interior)
        items.append({
            "k": k, "n": len(usable), "five_prime_entropy": h5, "interior_entropy": hi,
            "entropy_delta": round(h5 - hi, 4), "five_prime_position_entropy": per5,
            "interior_position_entropy": peri,
        })
    return {"n_usable": len(usable), "k_scans": items}

def length_class_offset(seqs, min_minor_fraction=0.05, max_delta=12):
    """多峰读长时，判断较长一类的额外碱基更像 5′ 还是 3′ 附加。"""
    counts = Counter(len(s) for s in seqs)
    if not counts:
        return {"n": 0, "modes": [], "passed": False}
    ranked = counts.most_common()
    primary_len, primary_n = ranked[0]
    n = sum(counts.values())
    modes = [{"length": L, "count": c, "fraction": round(c / n, 4)} for L, c in sorted(counts.items())]
    comparisons = []
    passed = False
    for L, c in ranked[1:]:
        if c / n < min_minor_fraction:
            continue
        delta = L - primary_len
        if delta == 0 or abs(delta) > max_delta:
            continue
        long_len, short_len = (L, primary_len) if delta > 0 else (primary_len, L)
        d = long_len - short_len
        longs = [s for s in seqs if len(s) == long_len]
        shorts = [s for s in seqs if len(s) == short_len]
        five = [s[:d] for s in longs]
        three = [s[-d:] for s in longs]
        h5, _ = normalized_base_entropy(five)
        h3, _ = normalized_base_entropy(three)
        # 若 long[d:] 与 short 的前缀分布接近，更像 5′ 附加；若 long[:-d] 接近 short，更像 3′ 附加。
        prefix_eq = sum(1 for s in longs if s[d:] in set(shorts)) / len(longs) if longs and len(longs) <= 50000 else None
        # 对大样本改用短序列前缀签名而不是全序列集合。
        short_sig = Counter(s[: min(16, short_len)] for s in shorts)
        long_as_5p = Counter(s[d:d + min(16, short_len)] for s in longs)
        long_as_3p = Counter(s[: min(16, short_len)] for s in longs)
        def l1(a, b):
            keys = set(a) | set(b)
            na, nb = sum(a.values()) or 1, sum(b.values()) or 1
            return round(sum(abs(a[k] / na - b[k] / nb) for k in keys) / 2.0, 4)
        five_sim = 1 - l1(long_as_5p, short_sig)
        three_sim = 1 - l1(long_as_3p, short_sig)
        prefer = "five_prime_extra" if five_sim - three_sim >= 0.1 else (
            "three_prime_extra" if three_sim - five_sim >= 0.1 else "unresolved")
        item = {"long_length": long_len, "short_length": short_len, "delta": d, "long_count": len(longs),
                "short_count": len(shorts), "five_prime_extra_entropy": h5, "three_prime_extra_entropy": h3,
                "match_if_drop_5p": five_sim, "match_if_drop_3p": three_sim, "prefer": prefer,
                "exact_suffix_match_rate": prefix_eq}
        if prefer == "five_prime_extra" and h5 >= 0.85:
            passed = True
        comparisons.append(item)
    return {"n": n, "modes": modes, "primary_length": primary_len, "comparisons": comparisons, "passed": passed}

def exact18_index(transcripts, k=18):
    idx = set()
    for seq in transcripts:
        s = seq.upper()
        for i in range(0, len(s) - k + 1):
            mer = s[i:i + k]
            if "N" not in mer:
                idx.add(mer)
    return idx

def exact18_map_rate(inserts, index, offset=0, k=18):
    hits = usable = 0
    for seq in inserts:
        frag = seq[offset:]
        if len(frag) < k:
            continue
        usable += 1
        mer = frag[:k]
        if "N" not in mer and mer in index:
            hits += 1
    return {"offset": offset, "usable": usable, "hits": hits,
            "rate": round(hits / usable, 4) if usable else 0.0}

def write_fasta(path, records):
    with Path(path).open("w") as handle:
        for i, seq in enumerate(records):
            handle.write(f">r{i}\n{seq}\n")

def parse_bowtie_stderr(text):
    """解析 bowtie 1.x 摘要。1.3.1 为 'at least one alignment'，部分版本带 reported。"""
    n = re.search(r"reads processed:\s+(\d+)", text)
    m = re.search(r"reads with at least one (?:reported )?alignment:\s+(\d+)", text)
    processed = int(n.group(1)) if n else 0
    hits = int(m.group(1)) if m else 0
    if n is None or m is None:
        raise RuntimeError("无法解析 bowtie 摘要，拒绝把缺失记录成 0 命中：\n" + text)
    return {"usable": processed, "hits": hits,
            "rate": round(hits / processed, 4) if processed else 0.0}

def bowtie_map_rate(inserts, index_prefix, offset, threads=4, mismatches=1, bowtie_bin="bowtie"):
    if shutil.which(bowtie_bin) is None and not Path(bowtie_bin).exists():
        raise FileNotFoundError(f"找不到 bowtie：{bowtie_bin}")
    usable = [s[offset:] for s in inserts if len(s) > offset]
    with tempfile.TemporaryDirectory(prefix="survey_bt_") as tmp:
        fa = Path(tmp) / "reads.fa"
        write_fasta(fa, usable)
        proc = subprocess.run(
            [bowtie_bin, "-f", "-v", str(mismatches), "-p", str(threads), "--norc",
             "-S", str(index_prefix), str(fa)],
            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, universal_newlines=True, check=False)
        text = proc.stderr
        parsed = parse_bowtie_stderr(text)
        if proc.returncode not in (0,) and parsed["usable"] == 0:
            raise RuntimeError(f"bowtie 失败：{text.strip()}")
        if parsed["usable"] == 0:
            parsed["usable"] = len(usable)
        parsed["offset"] = offset
        parsed["log"] = text.strip().splitlines()[-6:]
        return parsed

def alignment_offset_scan(inserts, aligner, max_offset=8):
    rows = []
    for k in range(0, max_offset + 1):
        rows.append(aligner(inserts, k))
    if not rows or not rows[0]["usable"]:
        return {"rows": rows, "best_offset": None, "rate_gain": 0.0, "passed": False}
    base = rows[0]["rate"]
    best = max(rows, key=lambda r: (r["rate"], -r["offset"]))
    gain = round(best["rate"] - base, 4)
    # 需要明显增益才认为存在 5′ 技术碱基；单独 k=0 最高则不通过。
    passed = bool(best["offset"] > 0 and gain >= 0.05 and best["rate"] >= 0.1)
    return {"rows": rows, "best_offset": best["offset"], "best_rate": best["rate"],
            "zero_offset_rate": base, "rate_gain": gain, "passed": passed}
