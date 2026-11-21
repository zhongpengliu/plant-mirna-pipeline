"""本目录脚本共用的表格、序列和坐标函数，不作 miRNA 身份筛选。"""
import csv
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent


def dna(seq):
    return seq.strip().upper().replace("U", "T")


def bounds(text):
    match = re.fullmatch(r"(\d+)\.\.(\d+)", text)
    if not match or int(match[1]) > int(match[2]):
        raise ValueError(f"无效区间：{text}")
    return int(match[1]), int(match[2])


def arm_bounds(start, end, strand, offset, length):
    """offset 为转录方向的 0-based 偏移；返回基因组 1-based 闭区间。"""
    if strand == "+":
        return start + offset, start + offset + length - 1
    return end - offset - length + 1, end - offset


def read_tsv(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, columns, rows):
    with path.open("x", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def unused(paths):
    for path in paths:
        if path.exists():
            raise SystemExit(f"已有输出，不覆盖：{path}")
