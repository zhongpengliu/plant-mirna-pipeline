"""06 的共享读写与坐标函数；三个步骤不重复实现这些基础操作。"""

import csv
import hashlib
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]  # 模块目录（本文件在 lib/）
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "scripts"))


def default_results():
    from project import settings
    return Path(settings(ROOT)["MIRNA_RUN_ROOT"]) / "modules/06_validation/results"

# 同一处定义四款软件及稳定前缀；软件顺序只用于显示，不参与代表排序。
TOOL_CODES = {"ShortStack": "SS", "miRador": "MR", "miRDeep-P2": "P2", "sRNAminer": "SR"}
MAP_FIELDS = (
    "mirscore_id", "source_ids", "tools", "original_ids", "chrom", "strand",
    "source_start", "source_end", "source_seq", "submitted_start", "submitted_end",
    "submitted_seq", "arm1_start", "arm1_end", "arm1_seq", "arm2_start", "arm2_end",
    "arm2_seq", "samples",
)
GROUP_FIELDS = ("chrom", "strand", "arm5p_start", "arm5p_end", "arm5p_seq",
                "arm3p_start", "arm3p_end", "arm3p_seq")


def require(condition, message):
    if not condition:
        raise SystemExit(message)


def number(value, integer=False):
    try:
        result = float(value)
    except (ValueError, TypeError):
        raise ValueError(f"不是数值：{value}") from None
    if not math.isfinite(result) or (integer and not result.is_integer()):
        raise ValueError(f"不是有限{'整数' if integer else '数值'}：{value}")
    return int(result) if integer else result


def dna(sequence):
    return sequence.upper().replace("U", "T")


def table(path, required=(), delimiter="\t"):
    require(path.is_file(), f"缺少输入：{path}")
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        fields = reader.fieldnames or []
        require(len(set(fields)) == len(fields), f"重复表头：{path}")
        require(set(required) <= set(fields), f"表头缺列：{set(required) - set(fields)}；{path}")
        rows = list(reader)
    require(all(None not in row and None not in row.values() for row in rows), f"行列数异常：{path}")
    return rows


def write_table(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows({field: row.get(field, "") for field in fields} for row in rows)


def indexed(rows, field):
    result = {row[field]: row for row in rows}
    require(len(result) == len(rows) and "" not in result, f"{field} 为空或重复")
    return result


def fasta(path):
    require(path.is_file(), f"缺少 FASTA：{path}")
    records, name = {}, None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            require(name not in records, f"FASTA 编号重复：{name}")
            records[name] = ""
        elif line.strip():
            require(name is not None, f"FASTA 缺标题：{path}")
            records[name] += dna(line.strip())
    return records


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_hashes(folder, manifest, expected):
    checks = {}
    for line in (folder / manifest).read_text().splitlines():
        checksum, filename = line.split()
        require(filename in expected and filename not in checks, "哈希清单有未知或重复文件")
        checks[filename] = checksum
    require(set(checks) == set(expected), "哈希清单不完整")
    for filename, checksum in checks.items():
        require(digest(folder / filename) == checksum, f"文件在前一步之后变动：{folder / filename}")


def arm(row, prefix):
    start, end = (number(row[f"{prefix}_{part}"], True) for part in ("start", "end"))
    seq = dna(row[f"{prefix}_seq"])
    require(start > 0 and end >= start and len(seq) == end - start + 1
            and set(seq) <= set("ACGT"), f"候选臂无效：{row['mirscore_id']}；{prefix}")
    return start, end, seq


def offset(start, end, precursor_start, precursor_end, strand):
    return start - precursor_start if strand == "+" else precursor_end - end


def genome_position(start, end, row):
    left, right = number(row["submitted_start"], True), number(row["submitted_end"], True)
    return (left + start - 1, left + end - 1) if row["strand"] == "+" else (right - end + 1, right - start + 1)


def group_key(row):
    return (row["chrom"], row["strand"], *(number(row[field], True) if field.endswith(("_start", "_end"))
            else row[field] for field in GROUP_FIELDS[2:]))


def prefix(tools):
    return "_".join(code for tool, code in TOOL_CODES.items() if tool in tools)


def tool_set(rows):
    return {tool for row in rows for tool in row["tools"].split(",")}
