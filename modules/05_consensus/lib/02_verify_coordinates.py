#!/usr/bin/env python3
"""02：严格核对原前体和双臂；不搜索替代位置。

输入：01_sources.tsv、参考基因组 FASTA 和 .fai。
输出：02_verified.tsv（全体来源及状态）、02_conflicts.tsv（待查来源）。
新 P2 来源已由上游换算，本步不再平移；原报告和上游换算量分别保留。
original_* 保存本步收到的坐标；新 P2 的原报告见 reported_interval / 01_p2_calls.tsv。
旧格式诊断选项只作用于 REPORTED 来源，不作用于新 NORMALIZED 来源。
VERIFIED 只说明序列/位置吻合，不认证 miRNA。
"""

import argparse
import re
import subprocess
from pathlib import Path

from consensus.common import SOURCE_COLS, read_table, revcomp, write_tsv


HERE = Path(__file__).resolve().parents[1]  # 模块目录（本文件在 lib/）
GENOME = HERE.parent / "03_reference/results/genome.fa"
COORD_FIELDS = ("start", "end", "arm1_start", "arm1_end", "arm2_start", "arm2_end")
OUT_COLS = SOURCE_COLS + ("verify_status", "verify_reason") + tuple(
    "original_" + field for field in COORD_FIELDS
) + ("coordinate_shift_nt", "coordinate_rule")


def normalize_coordinates(source, p2_mode):
    """只做一次确定的坐标换算，不按序列匹配结果挑选偏移量。

    附件所示源码：相对位置 r 从 1 开始。
    正链输出 B+r；正确 B+r-1，所以所有端点 -1。
    负链先用 L-B 代替 L-B+1，再用 E-r 代替 E-r+1，故所有端点 +2。
    两臂同量平移，序列和区间长度不变。此规则不适用于已修复的引擎。
    """
    row = dict(source)
    row.update({"original_" + field: source[field] for field in COORD_FIELDS})
    shift = 0
    if (source["tool"] == "miRDeep-P2" and source["coordinate_basis"] == "REPORTED"
            and p2_mode == "mirdp2-v1.1.4"):
        shift = {"+": -1, "-": 2}.get(source["strand"], 0)
    row["coordinate_shift_nt"] = str(shift)
    row["coordinate_rule"] = "MIRDP2_V1_1_4_OUTPUT" if shift else "REPORTED_OR_INFERRED"
    if source["coordinate_basis"] == "NORMALIZED":
        row["coordinate_rule"] = "UPSTREAM_P2_NORMALIZED"
    for field in COORD_FIELDS:
        # 空的另一臂保持为空；非法坐标交给 verify 标为 REVIEW。
        if shift and re.fullmatch(r"\d+", source[field]):
            row[field] = str(int(source[field]) + shift)
    return row


class Genome:
    def __init__(self, path):
        self.path = path
        index = Path(str(path) + ".fai")
        if not path.is_file() or not index.is_file():
            raise SystemExit(f"需要参考基因组 FASTA 与 .fai：{path}")
        self.lengths = {}
        for line in index.read_text().splitlines():
            chrom, length, *_ = line.split("\t")
            self.lengths[chrom] = int(length)

    def transcript(self, chrom, strand, start, end):
        if chrom not in self.lengths or not 1 <= start <= end <= self.lengths[chrom]:
            return None
        result = subprocess.run(
            ["samtools", "faidx", str(self.path), f"{chrom}:{start}-{end}"],
            capture_output=True, text=True,
        )
        if result.returncode or not result.stdout.startswith(">"):
            return None
        seq = "".join(result.stdout.splitlines()[1:]).upper()
        if len(seq) != end - start + 1:
            return None
        return revcomp(seq) if strand == "-" else seq


def parse_bounds(row, problems):
    try:
        start, end = int(row["start"]), int(row["end"])
    except ValueError:
        problems.append("缺少完整前体坐标")
        return None
    if start < 1 or end < start:
        problems.append("完整前体坐标不是有效 1-based 闭区间")
        return None
    return start, end


def check_reported_interval(row, start, end, problems):
    if row["coordinate_basis"] not in ("REPORTED", "NORMALIZED"):
        return
    reported = row["reported_interval"]
    if row["tool"] in ("ShortStack", "sRNAminer"):
        match = re.fullmatch(r"([^:]+):(\d+)-(\d+)", reported)
        same = bool(match and (match[1], int(match[2]), int(match[3])) ==
                    (row["chrom"], start, end))
    elif row["tool"] == "miRDeep-P2":
        match = re.fullmatch(r"(\d+)\.\.(\d+)", reported)
        # reported_interval 始终保留原文；比较时使用已记录的显式换算量。
        try:
            shift = int(row.get("upstream_coordinate_shift_nt", "")
                        if row["coordinate_basis"] == "NORMALIZED"
                        else row.get("coordinate_shift_nt", "0"))
        except ValueError:
            problems.append("P2 上游坐标换算量无效")
            return
        if row["coordinate_basis"] == "NORMALIZED":
            mode = row.get("upstream_coordinate_mode", "")
            expected = {"+": -1, "-": 2}.get(row["strand"])
            if (mode not in ("reported", "mirdp2-v1.1.4")
                    or shift != (expected if mode == "mirdp2-v1.1.4" else 0)):
                problems.append("P2 上游坐标模式与换算量不一致")
        same = bool(match and (int(match[1]) + shift, int(match[2]) + shift) == (start, end))
    else:
        same = False
    if not same:
        problems.append("报告前体坐标与登记坐标不一致")


def check_arm(row, number, precursor, start, end, problems):
    label = f"第{number}条臂"
    fields = [row[f"arm{number}_{part}"] for part in ("start", "end", "seq")]
    if not any(fields):
        if number == 1 or row["coordinate_basis"] == "NORMALIZED":
            problems.append("缺少候选成熟臂")
        return
    if not all(fields):
        problems.append(f"{label}坐标或序列不完整")
        return
    try:
        arm_start, arm_end = int(fields[0]), int(fields[1])
    except ValueError:
        problems.append(f"{label}坐标无效")
        return
    arm_seq = fields[2]
    if (arm_start < start or arm_end > end or arm_start > arm_end or
            len(arm_seq) != arm_end - arm_start + 1 or set(arm_seq) - set("ACGT")):
        problems.append(f"{label}超出前体或长度/碱基无效")
        return
    offset = arm_start - start if row["strand"] == "+" else end - arm_end
    if precursor[offset:offset + len(arm_seq)] != arm_seq:
        problems.append(f"{label}序列与报告位置的前体不一致")
    # 下方另核对整个前体与基因组，所以两臂同时受到基因组核验约束。


def verify(row, genome):
    problems = [note.removeprefix("ERROR: ") for note in row["source_note"].split("; ")
                if note.startswith("ERROR: ")]
    if (row["coordinate_basis"] not in ("REPORTED", "INFERRED", "NORMALIZED")
            or (row["coordinate_basis"] == "NORMALIZED" and row["tool"] != "miRDeep-P2")):
        problems.append("坐标来源标记无效")
    if row["strand"] not in ("+", "-"):
        problems.append("链方向无效")
    bounds = parse_bounds(row, problems)
    seq = row["precursor_seq"]
    if not seq or set(seq) - set("ACGT"):
        problems.append("完整前体序列为空或含非 A/C/G/T 碱基")
    if bounds:
        start, end = bounds
        check_reported_interval(row, start, end, problems)
        if len(seq) != end - start + 1:
            problems.append("前体序列长度与坐标长度不一致")
        if row["strand"] in ("+", "-"):
            observed = genome.transcript(row["chrom"], row["strand"], start, end)
            if observed is None:
                problems.append("参考基因组中不存在该区间")
            elif observed != seq:
                problems.append("前体序列与报告坐标处的参考基因组不一致")
            for number in (1, 2):
                check_arm(row, number, seq, start, end, problems)
    return "REVIEW" if problems else "VERIFIED", "; ".join(dict.fromkeys(problems))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, default=HERE / "results_v3")
    parser.add_argument("--genome-fasta", type=Path, default=GENOME)
    parser.add_argument("--p2-coordinate-mode", choices=("reported", "mirdp2-v1.1.4"),
                        default="reported", help="本服务器已诊断的 P2 源码用 mirdp2-v1.1.4；默认不转换")
    args = parser.parse_args()
    verified_out = args.results_dir / "02_verified.tsv"
    conflicts_out = args.results_dir / "02_conflicts.tsv"
    if verified_out.exists() or conflicts_out.exists():
        parser.error(f"已有 02 输出，拒绝覆盖：{args.results_dir}")
    sources = read_table(args.results_dir / "01_sources.tsv", required=SOURCE_COLS)
    ids = [row["source_id"] for row in sources]
    if "" in ids or len(ids) != len(set(ids)):
        parser.error("01 来源表存在空白或重复 source_id")
    genome = Genome(args.genome_fasta)
    rows = []
    for source in sources:
        working = normalize_coordinates(source, args.p2_coordinate_mode)
        status, reason = verify(working, genome)
        rows.append({**working, "verify_status": status, "verify_reason": reason})
    conflicts = [row for row in rows if row["verify_status"] != "VERIFIED"]
    write_tsv(verified_out, OUT_COLS, rows)
    write_tsv(conflicts_out, OUT_COLS, conflicts)
    print(f"02 核验 {len(rows)} 条来源：VERIFIED={len(rows) - len(conflicts)}，待查={len(conflicts)}")
    print("新 P2 已在上游换算，本步不重复平移；原报告与上游换算量仍保留，预测序列未修改。")
    print(f"输出：{verified_out}、{conflicts_out}")


if __name__ == "__main__":
    main()
