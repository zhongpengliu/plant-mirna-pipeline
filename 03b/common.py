"""03b 共用的 FASTA、TSV 和参考路径。序列统一成大写 DNA 字母。"""
import csv
import gzip
from pathlib import Path
import tomllib

IUPAC = frozenset("ACGTRYSWKMBDHVN")


def settings():
    return tomllib.loads(Path("database.toml").read_text())


def fasta(path):
    """支持换行和 gzip。完整标题交给各来源的解析函数。"""
    opener = gzip.open if str(path).endswith(".gz") else open
    header = None
    parts = []
    with opener(path, "rt") as data:
        for line in data:
            line = line.strip()
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(parts).upper().replace("U", "T")
                header = line[1:]
                parts = []
            elif line:
                if not header:
                    raise ValueError(f"{path} 缺少 FASTA 标题")
                parts.append(line)
    if not header:
        raise ValueError(f"{path} 没有 FASTA 记录")
    yield header, "".join(parts).upper().replace("U", "T")


def table(path):
    with open(path, newline="") as data:
        yield from csv.DictReader(data, delimiter="\t")


def write_table(path, columns, rows):
    with open(path, "x", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def write_unique(path, prefix, sequences):
    """固定顺序，每条序列仅保存一次，调用方负责保留全部来源。"""
    ids = {}
    with open(path, "x") as out:
        for number, seq in enumerate(sorted(set(sequences)), 1):
            if not seq or not IUPAC.issuperset(seq):
                raise ValueError(f"{path} 序列无效 {seq[:30]}")
            ids[seq] = f"{prefix}{number:07d}"
            out.write(f">{ids[seq]}\n{seq}\n")
    if not ids:
        raise ValueError(f"{path} 无可用序列")
    return ids
