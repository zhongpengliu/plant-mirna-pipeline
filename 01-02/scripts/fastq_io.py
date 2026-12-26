"""两个步骤共用的输入位置、单端样本表和四行 FASTQ 读取。"""
import csv
import re
from pathlib import Path

from isal import igzip

from project import EXPECTED_LENGTH, RAW

SAMPLES = Path("samples.tsv")

# 仪器、Run、Flowcell、Lane。无此信息时仍保留该 read，按文件随机抽样。
ORIGIN = re.compile(rb"^@([^:\s]+):(\d+):([^:\s]+):(\d+):")
UNKNOWN_SOURCE = ("UNKNOWN",) * 4


def origin(header):
    match = ORIGIN.match(header)
    if not match:
        return UNKNOWN_SOURCE
    return tuple(field.decode("ascii") for field in match.groups())


def read_samples(table=SAMPLES, raw=RAW):
    with table.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if not rows:
        raise ValueError("样本表为空")
    names, replicates, paths = set(), set(), set()
    for row in rows:
        name, group, rep = row["sample"], row["group"], row["replicate"]
        if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", name) or not group or not rep:
            raise ValueError(f"样本名、组或重复号有误 {row}")
        if not row.get("fastq") or row["fastq"].startswith("-") or not row["fastq"].endswith((".fq.gz", ".fastq.gz")) or Path(row["fastq"]).name != row["fastq"]:
            raise ValueError(f"请填写原始目录内的单端 .fq.gz 或 .fastq.gz 文件名 {row}")
        path = raw / row["fastq"]
        # 具体文件是否缺失或损坏交给 01a 逐样本隔离。
        if name in names or (group, rep) in replicates or path.resolve() in paths:
            raise ValueError(f"样本、组内重复号或文件重复 {row}")
        names.add(name)
        replicates.add((group, rep))
        paths.add(path.resolve())
    stems = {r["fastq"].rsplit(".", 2)[0] for r in rows}
    if len(stems) != len(rows):
        raise ValueError("同名 .fq.gz 与 .fastq.gz 会导致 FastQC 报告冲突")
    return rows


def records(path):
    """流式检查四行结构、非空序列和等长质量。完整读到 gzip 末尾。"""
    with igzip.open(path, "rb") as f:
        for number, header in enumerate(f, 1):
            seq = f.readline().rstrip(b"\r\n").upper()
            plus = f.readline()
            qual = f.readline().rstrip(b"\r\n")
            if (not header.startswith(b"@") or not header[1:].strip()
                    or not plus.startswith(b"+") or not seq or len(seq) != len(qual)):
                raise ValueError(f"{path.name} 第 {number} 条 FASTQ 记录错误或截断")
            yield header, seq, qual


def write_table(path, rows):
    """用第一行的字段名写 TSV，禁止覆盖。"""
    with path.open("x") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]) if rows else ["sample"], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
