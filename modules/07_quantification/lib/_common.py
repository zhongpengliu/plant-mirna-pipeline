"""07 的文件读写；不单独运行，不依赖 05/06 的 Python 实现。"""

import csv
import hashlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]  # 模块目录（本文件在 lib/）
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "scripts"))


def project_context():
    from project import settings, load_samples
    return settings(ROOT), load_samples(ROOT)

TOOLS = {"ShortStack": "SS", "miRador": "MR", "miRDeep-P2": "P2", "sRNAminer": "SR"}
UPSTREAM, DOWNSTREAM = 2, 5


def require(condition, message):
    if not condition:
        raise SystemExit(message)


def dna(sequence):
    return sequence.upper().replace("U", "T")


def table(path, required=()):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        require(len(set(fields)) == len(fields) and set(required) <= set(fields), f"表头缺列或重复：{path}")
        rows = list(reader)
    require(all(None not in r and None not in r.values() for r in rows), f"表格行列数不一致：{path}")
    return rows


def write_table(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows({k: r.get(k, "") for k in fields} for r in rows)


def fasta(path):
    """逐条读取，避免把全部无冗余 reads 装入内存。"""
    name, sequence = None, []
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, dna("".join(sequence))
                name, sequence = line[1:].strip(), []
                require(name and not any(c.isspace() for c in name), f"FASTA 标题有空白或为空：{path}")
            elif line.strip():
                require(name is not None, f"FASTA 缺标题：{path}")
                sequence.append(line.strip())
    if name is not None:
        yield name, dna("".join(sequence))


def fasta_dict(path):
    records = list(fasta(path))
    result = dict(records)
    require(len(result) == len(records), f"FASTA 编号重复：{path}")
    return result


def sha256(path):
    result = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            result.update(chunk)
    return result.hexdigest()


def check_inputs(results):
    """小参考和 reads 都固定；不能用改过的输入整理另一轮比对。"""
    for row in table(results / "01_inputs.tsv", ("file", "sha256")):
        path = results / row["file"]
        require(path.is_file() and sha256(path) == row["sha256"], f"01 输入在准备后改变或缺失：{path}")
