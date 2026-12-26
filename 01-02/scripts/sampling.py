"""按 01a 的测序来源占比分配名额。先选原始记录序号，再读一次原文件。"""
import csv
import random
from collections import Counter
from pathlib import Path

from isal import igzip

from fastq_io import RAW, origin, records

QC = Path("01a_raw_qc")
SOURCE = ("instrument", "run", "flowcell", "lane")
SEED = 24101


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def allocate(counts):
    """总量上限 100 万。按剩余容量逐次用最大余数法分配，不超额、不重复。"""
    n = min(sum(counts.values()), 1_000_000)
    if n < 4:
        raise ValueError("记录不足，无法拆分三个集合")
    left = counts.copy()
    quotas = {key: {} for key in counts}
    for label, size in zip("ABC", (n - 2*(n//4), n//4, n//4)):
        total = sum(left.values())
        parts = {k: divmod(left[k]*size, total) for k in left}
        extra = size - sum(q for q, _ in parts.values())
        order = sorted(left, key=lambda k: (-parts[k][1], k))
        for i, k in enumerate(order):
            num = parts[k][0] + (i < extra)
            quotas[k][label] = num
            left[k] -= num
    return quotas


def sample_reads(row, folder):
    name = row["sample"]
    counts = {tuple(r[k] for k in SOURCE): int(r["reads"])
              for r in table(QC / "technical_sources.tsv") if r["sample"] == name}
    if sum(counts.values()) != int(row["reads"]):
        raise ValueError(f"{name} 来源计数与 01a 不一致")
    quotas = allocate(counts)
    rng = random.Random(f"{SEED}/{name}")
    chosen, summary = {}, []
    for key in sorted(counts):
        quota = quotas[key]
        # 每个来源只无放回抽一次。互斥性基于原文件中的记录位置，不基于序列。
        positions = rng.sample(range(counts[key]), sum(quota.values()))
        labels = (part for part in "ABC" for _ in range(quota[part]))
        chosen[key] = dict(zip(positions, labels, strict=True))
        summary.append(dict(sample=name, **dict(zip(SOURCE, key)), raw=counts[key], **quota))

    reads = {part: [] for part in "ABC"}
    seen = Counter()
    for h, seq, qual in records(RAW / row["fastq"]):
        key = origin(h)
        label = chosen[key].get(seen[key])
        seen[key] += 1
        if label:
            reads[label].append(h.rstrip(b"\r\n") + b"\n" + seq + b"\n+\n" + qual + b"\n")
    if seen != counts:
        raise ValueError(f"{name} 原始文件的来源或记录数发生变化")
    for part, records_part in reads.items():
        if len(records_part) != sum(r[part] for r in summary):
            raise ValueError(f"{name} {part} 抽样数与配额不符")
        rng.shuffle(records_part)
        with igzip.open(folder / f"{part}.fq.gz", "xb", compresslevel=1) as f:
            f.writelines(records_part)
    return summary
