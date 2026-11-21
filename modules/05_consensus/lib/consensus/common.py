"""01/02 共用的表格和序列读取函数；不包含任何生物学筛选规则。"""

import csv
from pathlib import Path


SOURCE_COLS = (
    "source_id", "tool", "original_id", "chrom", "strand", "coordinate_basis",
    "reported_interval", "start", "end", "precursor_seq", "arm1_start",
    "arm1_end", "arm1_seq", "arm2_start", "arm2_end", "arm2_seq",
    "samples", "source_note",
    # P2 已在上游换算坐标，但此来源表只放原预测；评分窗口在 04 才生成。
    "upstream_table", "upstream_coordinate_mode", "upstream_coordinate_shift_nt",
    "sample_count", "call_count", "source_candidate_ids",
)


def dna(seq):
    return seq.upper().replace("U", "T")


def revcomp(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def read_table(path, delimiter="\t", required=(), loose_last_column=False):
    """读取表格；miRador 最后一列可能含未加引号的逗号，需收回该列。"""
    if not path.is_file():
        raise SystemExit(f"缺少输入：{path}")
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter=delimiter)
        header = next(reader, [])
        missing = set(required) - set(header)
        if missing:
            raise SystemExit(f"表头缺列 {sorted(missing)}：{path}；请确认上游表来自当前版本。")
        rows = []
        for line_number, fields in enumerate(reader, 2):
            if loose_last_column and len(fields) > len(header):
                fields = fields[:len(header) - 1] + [delimiter.join(fields[len(header) - 1:])]
            if len(fields) != len(header):
                raise SystemExit(f"列数不符：{path}:{line_number}")
            rows.append(dict(zip(header, fields)))
    return rows


def read_fasta(path, shortstack=False):
    if not path.is_file():
        raise SystemExit(f"缺少 FASTA：{path}")
    records = {}
    name = None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            header = line[1:].strip()
            name = header.split()[0]
            if shortstack:
                name = name.split("::")[0]
            if not name or name in records:
                raise SystemExit(f"FASTA ID 为空或重复：{path}: {name}")
            records[name] = {"header": header, "seq": ""}
        elif name:
            records[name]["seq"] += dna(line.strip())
    return records


def write_tsv(path: Path, columns, rows):
    with path.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t",
                                lineterminator="\n", extrasaction="raise")
        writer.writeheader()
        writer.writerows(rows)
