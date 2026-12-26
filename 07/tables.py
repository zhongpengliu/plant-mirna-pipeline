"""07 公用 TSV 读写。每个步骤在 07 目录运行，输出只新建。"""
import csv
from pathlib import Path


def table(path):
    with Path(path).open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        rows = list(reader)
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f"{path} 表头异常")
        if any(None in row or None in row.values() for row in rows):
            raise ValueError(f"{path} 列数错误")
        return rows


def indexed(path, key):
    rows = table(path)
    index = {r[key]: r for r in rows}
    if not index or "" in index or len(index) != len(rows):
        raise ValueError(f"{path} 的 {key} 为空或重复")
    return index


def write(path, rows, fields=None):
    with Path(path).open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def new_folder(path):
    out = Path(path)
    if out.exists() or out.is_symlink():
        raise FileExistsError(f"{path} 已存在，请保留原结果并换新目录")
    out.mkdir()
    return out


def fasta(path):
    seqs = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            key = line[1:].split()[0]
            if key in seqs:
                raise ValueError(f"{path} 序列编号重复")
            seqs[key] = ""
        elif line:
            seqs[key] += line.strip().upper().replace("U", "T")
    return seqs
