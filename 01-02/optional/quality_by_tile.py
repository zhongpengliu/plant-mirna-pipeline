"""01b 的逐条统计。按物理 Tile 累积质量和碱基直方图，不保存序列或读段名。"""
import re
from collections import defaultdict
from itertools import batched

import numpy as np

from fastq_io import records

# 仪器 / Run / Flowcell / Lane / Tile。x、y 必须存在，允许坐标后有 UMI。
HEADER = re.compile(rb"^@([^:\s]+):(\d+):([^:\s]+):(\d+):(\d+):-?\d+:-?\d+(?=[:\s]|$)")
UNKNOWN = ("UNKNOWN",) * 5
BASE_CODE = np.full(256, 255, dtype=np.uint8)
BASE_CODE[list(b"ACGTN")] = np.arange(5)
PHRED = np.arange(94)


def source_key(header):
    match = HEADER.match(header)
    return tuple(x.decode("ascii") for x in match.groups()) if match else UNKNOWN


def add_chunk(histogram, bits, length, reads):
    """每行对应一个测序周期。前94列是 Q0–Q93，接着 A C G T N 和 Q≤10 或 N。"""
    bases = BASE_CODE[np.frombuffer(b"".join(s for s, _ in reads), dtype=np.uint8)].reshape(-1, length)
    scores = np.frombuffer(b"".join(q for _, q in reads), dtype=np.uint8).reshape(-1, length) - 33
    if scores.max() > 93 or bases.max() > 4:
        raise ValueError("碱基或质量超出 ACGTN / Phred+33 范围")
    for data, start, width in [(scores, 0, 94), (bases, 94, 5)]:
        index = data + width * np.arange(length, dtype=np.int32)
        counts = np.bincount(index.ravel(), minlength=length*width)
        histogram[:length, start:start+width] += counts.reshape(length, width)
    bad = (scores <= 10) | (bases == 4)
    histogram[:length, 99] += bad.sum(axis=0)
    # 每条 read 每周期只占一位，用于多个异常周期的并集，按实际测序长度分开。
    bits[length].extend(np.packbits(bad, axis=1, bitorder="little").tobytes())
    return int(np.any(bases == 4, axis=1).sum())


def scan(path):
    counts = {}
    masks = defaultdict(lambda: defaultdict(bytearray))
    n_reads = 0
    for block in batched(records(path), 32768):
        groups = defaultdict(list)
        for header, seq, qual in block:
            groups[source_key(header), len(seq)].append((seq, qual))
        for (tile, length), reads in groups.items():
            if tile not in counts:
                counts[tile] = np.zeros((length, 100), dtype=np.int64)
            if length > len(counts[tile]):
                counts[tile] = np.pad(counts[tile], ((0, length-len(counts[tile])), (0, 0)))
            n_reads += add_chunk(counts[tile], masks[tile], length, reads)
    if not counts:
        raise ValueError(f"{path.name} 没有 FASTQ 记录")
    return counts, masks, n_reads


def union_counts(bits, cycles):
    """cycles 在程序内从 0 开始。返回覆盖任一指定周期、及其中任一周期 Q≤10 或 N 的 read 数。"""
    exposed = affected = 0
    for length, packed in bits.items():
        selected = [i for i in cycles if i < length]
        if not selected:
            continue
        data = np.frombuffer(packed, dtype=np.uint8).reshape(-1, (length+7)//8)
        exposed += len(data)
        mask = np.zeros(length, dtype=np.uint8)
        mask[selected] = 1
        for_byte = np.packbits(mask, bitorder="little")
        if len(selected) == 1:
            col = selected[0]//8
            affected += int(np.count_nonzero(data[:, col] & for_byte[col]))
        else:
            affected += int(np.count_nonzero(np.any(data & for_byte, axis=1)))
    return exposed, affected


def cycle_metrics(hist):
    """原始计数汇总后再计算均值、分位数、比例和每碱基平均预测错误概率。"""
    q = hist[:, :94]
    n = q.sum(axis=1)
    if not np.array_equal(n, hist[:, 94:99].sum(axis=1)):
        raise ValueError("碱基与质量直方图总数不一致")
    cols = {"covered_reads": n, "mean_Q": (q @ PHRED) / n}
    cumulative = np.cumsum(q, axis=1)
    for p in [5, 10, 25, 50, 75, 90]:
        cols[f"Q_p{p}"] = (cumulative*100 >= n[:, None]*p).argmax(axis=1)
    cols.update(Q_le5=q[:, :6].sum(axis=1), Q_le10=q[:, :11].sum(axis=1),
                Q_lt20=q[:, :20].sum(axis=1), Q_ge30=q[:, 30:].sum(axis=1))
    for i, base in enumerate("ACGTN"):
        cols[base] = hist[:, 94+i]
    cols["low_or_N"] = hist[:, 99]
    for field in ["Q_le5", "Q_le10", "Q_lt20", "Q_ge30", "N", "low_or_N"]:
        cols[field+"_pct"] = 100*cols[field]/n
    cols["mean_error_prob"] = (q * (10.0**(-PHRED/10))).sum(axis=1)/n
    return cols
