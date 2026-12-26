"""按每一阶段的实际序列位置统计质量。4N 文库的插入第 1 位对应原始第 5 位。"""
from collections import defaultdict
import numpy as np

FIELDS = ("reads", "sum_Q", "Q_lt20", "Q_ge30", "Q_le10", "N", "low_or_N")


def pct(a, b):
    return round(100*int(a)/int(b), 7) if b else "NA"


def stats(counts):
    row = dict(zip(FIELDS, map(int, counts)))
    row["mean_Q"] = round(row["sum_Q"]/row["reads"], 7)
    for key in FIELDS[2:]:
        row[key+"_pct"] = pct(row[key], row["reads"])
    return row


class Profile:
    """按来源和长度分块累加，无需把整份 FASTQ 放入内存。"""
    def __init__(self):
        self.blocks = defaultdict(list)
        self.sums = {}

    def add(self, source, read):
        key = source, len(read)
        block = self.blocks[key]
        block.append((read.sequence, read.qualities))
        if len(block) == 8192:
            self.flush(key)

    def flush(self, key):
        block = self.blocks[key]
        if not block:
            return
        size = key[1]
        if key not in self.sums:
            self.sums[key] = np.zeros((size, len(FIELDS)), dtype=np.int64)
        seq, qual = zip(*block)
        n = np.frombuffer("".join(seq).upper().encode(), dtype="u1").reshape(-1, size) == ord("N")
        q = np.frombuffer("".join(qual).encode(), dtype="u1").reshape(-1, size) - 33
        if q.max() > 93:
            raise ValueError("质量字符超出 Phred+33 范围")
        h = self.sums[key]
        h[:, 0] += len(block)
        for j, v in enumerate((q, q < 20, q >= 30, q <= 10, n, (q <= 10) | n), 1):
            h[:, j] += v.sum(axis=0, dtype=np.int64)
        block.clear()

    def export(self, sample, stage, focus=None):
        for key in self.blocks:
            self.flush(key)
        maxlen = max(s for _, s in self.sums)
        by = defaultdict(lambda: np.zeros((maxlen, len(FIELDS)), dtype=np.int64))
        for (source, size), matrix in self.sums.items():
            # all 按实际覆盖计数。指定位置后，另用同一批足够长的读段比较左右相邻位置。
            for label in ["all", str(size)]:
                by["all", label][:size] += matrix
            by[source, "all"][:size] += matrix
            if focus and size >= focus + 1:
                by["all", f"ge{focus+1}"][:size] += matrix
        rows = []
        for (source, label), matrix in sorted(by.items()):
            for cycle, counts in enumerate(matrix, 1):
                if counts[0]:
                    rows.append(dict(sample=sample, stage=stage, source=source, length=label,
                                     cycle=cycle, **stats(counts)))
        total = stats(by["all", "all"].sum(axis=0))
        total["bases"] = total.pop("reads")
        total["reads"] = int(by["all", "all"][0, 0])
        return rows, total
