"""06 公用文本读写。所有表均用 UTF-8，TSV 只新建不覆盖。"""
import csv
from pathlib import Path


def table(path):
    with Path(path).open(newline="") as f:
        return list(csv.DictReader(f, delimiter="," if str(path).endswith(".csv") else "\t"))


def indexed(path, name):
    rows = table(path)
    result = {r[name]: r for r in rows}
    if len(result) != len(rows) or "" in result:
        raise ValueError(f"{path} 中 {name} 为空或重复")
    return result


def write(path, rows, fields=None):
    with Path(path).open("x", newline="") as f:
        out = csv.DictWriter(f, fieldnames=fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def fasta(path):
    seqs = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            key = line[1:].split()[0]
            if key in seqs:
                raise ValueError((path, key))
            seqs[key] = ""
        elif line:
            seqs[key] += line.strip().upper().replace("U", "T")
    return seqs
