"""09 共用的 FASTA、TSV 读写。所有表保留原始 ID。"""
import csv
from pathlib import Path


def rows(path):
    with Path(path).open(newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def save(path, columns, data):
    with Path(path).open("x", newline="") as f:
        writer = csv.DictWriter(f, columns.split(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def indexed(data, key):
    result = {}
    for row in data:
        name = row[key]
        if not name or name in result:
            raise ValueError(f"编号缺失或重复 {key} {name}")
        result[name] = row
    return result


def fasta(path):
    name, seq = None, []
    with Path(path).open() as f:
        for line in f:
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq).upper().replace("U", "T")
                name, seq = line[1:].split()[0], []
            elif line.strip():
                if not name:
                    raise ValueError(f"{path} FASTA 标题缺失")
                seq.append(line.strip())
    if name:
        yield name, "".join(seq).upper().replace("U", "T")


def joined(values):
    return ";".join(sorted(set(values)))
