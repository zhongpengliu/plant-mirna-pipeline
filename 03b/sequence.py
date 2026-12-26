"""按 03a 的 FASTA 索引提取 1-based 闭区间。反向互补保留简并碱基含义。"""
from pathlib import Path

COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def fai(path):
    index = {}
    for line in Path(str(path) + ".fai").read_text().splitlines():
        name, length, offset, bases, width = line.split("\t")
        index[name] = tuple(map(int, (length, offset, bases, width)))
    return index


def fetch(genome, index, chrom, start, end, strand):
    length, offset, bases, width = index[chrom]
    if not 1 <= start <= end <= length or strand not in {"+", "-"}:
        raise ValueError(f"无效区间 {chrom} {start} {end} {strand}")

    def position(i):
        line, column = divmod(i - 1, bases)
        return offset + line * width + column

    genome.seek(position(start))
    raw = genome.read(position(end) - position(start) + 1)
    seq = raw.translate(None, b"\r\n").decode("ascii").upper()
    if len(seq) != end - start + 1:
        raise ValueError(f"提取长度异常 {chrom} {start} {end}")
    return seq if strand == "+" else revcomp(seq)
