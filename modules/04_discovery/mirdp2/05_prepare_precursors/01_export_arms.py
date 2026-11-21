#!/usr/bin/env python3
"""只为植物规则已保留的 P2 调用恢复另一臂，不引入未通过筛选的候选。

输入：每个样本 *_filter_P_prediction 和同目录 *_predictions。
输出：01_arms.tsv（全部调用）、01_conflicts.tsv（不可靠的匹配）。
通过 pri_id、mature_query、mature_seq、pre_seq 精确匹配中间记录。
pre_seq 必须恰好等于 mature+loop+star 或 star+loop+mature；由此恢复
两臂偏移，不用存在长度偏差的 star_beg/end，也不把前体末尾任意长度当另一臂。
坐标模式必须显式指定；本服务器已诊断版本：正链 -1，负链 +2。
"""
import argparse
import csv
import importlib.util
from collections import defaultdict
from pathlib import Path
from common import HERE, arm_bounds, bounds, dna, unused, write_tsv

_spec = importlib.util.spec_from_file_location("discovery", HERE.parents[1] / "lib/discovery.py")
_discovery = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_discovery)

RAW = ("chrom", "strand", "mature_id", "precursor_id", "reported_mature_pos",
       "reported_precursor_pos", "mature_seq", "original_precursor_seq")
COLS = ("candidate_id", "sample", "filtered_file", "prediction_file") + RAW + (
    "coordinate_mode", "coordinate_shift_nt", "source_start", "source_end",
    "mature_start", "mature_end", "other_start", "other_end", "other_seq",
    "loop_seq", "mature_arm", "arm_evidence", "export_status", "reason")


def predictions(path):
    """按每个 score_star 开始的预测块读取；忽略 read 比对行。"""
    record = {}
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            key = fields[0].strip()
            if key == "score_star" and record:
                yield record
                record = {}
            if len(fields) == 2:
                record[key] = fields[1].strip()
    if record:
        yield record


def key(record):
    return (record.get("pri_id"), record.get("mature_query"),
            dna(record.get("mature_seq", "")), dna(record.get("pre_seq", "")))


def recover(row, matches, mode):
    """结构推定的另一臂不是已观察到的 reads；不做跨记录拼接。"""
    shift = {"+": -1, "-": 2}[row["strand"]] if mode == "mirdp2-v1.1.4" else 0
    start, end = bounds(row["reported_precursor_pos"])
    start, end = start + shift, end + shift
    mature_start, mature_end = bounds(row["reported_mature_pos"])
    row.update(coordinate_mode=mode, coordinate_shift_nt=shift,
               source_start=start, source_end=end)
    # 重复的等价预测块可以去重；不同的另一臂方案必须单列待查。
    options = {(r.get("mature_arm", ""), dna(r.get("loop_seq", "")),
                dna(r.get("star_seq", ""))) for r in matches}
    if len(options) != 1:
        raise ValueError("未找到匹配中间记录" if not options else "匹配到多个不同双臂方案")
    order, loop, other = options.pop()
    mature, precursor = row["mature_seq"], row["original_precursor_seq"]
    if not loop or not other or order not in ("first", "second"):
        raise ValueError("中间记录缺少成熟臂顺序、环区或另一臂")
    expected = mature + loop + other if order == "first" else other + loop + mature
    if precursor != expected or len(precursor) != end - start + 1:
        raise ValueError("原前体不能由中间记录两臂与环区精确重建")
    if set(expected) - set("ACGT"):
        raise ValueError("前体或候选臂含非 A/C/G/T 碱基")
    m_offset = 0 if order == "first" else len(other) + len(loop)
    o_offset = len(mature) + len(loop) if order == "first" else 0
    m_bounds = arm_bounds(start, end, row["strand"], m_offset, len(mature))
    if m_bounds != (mature_start + shift, mature_end + shift):
        raise ValueError("成熟候选报告坐标与原前体中的偏移不一致")
    o_start, o_end = arm_bounds(start, end, row["strand"], o_offset, len(other))
    row.update(mature_start=m_bounds[0], mature_end=m_bounds[1],
               other_start=o_start, other_end=o_end, other_seq=other,
               loop_seq=loop, mature_arm=order,
               arm_evidence="P2_STRUCTURE_PREDICTED_NOT_READ_VALIDATED")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=HERE.parent / "results/run")
    parser.add_argument("--libraries", type=Path, default=HERE.parent / "inputs/libraries.tsv",
                        help="独立来源表（sample/fastq）；不凭目录名猜测样本")
    parser.add_argument("--coordinate-mode", required=True,
                        choices=("reported", "mirdp2-v1.1.4"))
    args = parser.parse_args()
    out = HERE / "results"
    out.mkdir(exist_ok=True)
    unused([out / "01_arms.tsv", out / "01_conflicts.tsv"])
    try:
        files = _discovery.p2_files(args.run_dir.resolve(), args.libraries.resolve())
    except (OSError, ValueError) as error:
        parser.error(str(error))
    rows = []
    for sample, file in files:
        prediction = file.with_name(file.name.removesuffix("_filter_P_prediction") + "_predictions")
        if not prediction.is_file():
            parser.error(f"缺少中间记录：{prediction}")
        index = defaultdict(list)
        for record in predictions(prediction):
            index[key(record)].append(record)
        with file.open() as handle:
            for fields in csv.reader(handle, delimiter="\t"):
                if len(fields) != 8:
                    parser.error(f"最终预测表不是 8 列：{file}")
                row = dict.fromkeys(COLS, "")
                row.update(zip(RAW, fields))
                for field in ("mature_seq", "original_precursor_seq"):
                    row[field] = dna(row[field])
                row.update(candidate_id=f"P2C{len(rows)+1:06d}",
                           sample=sample,
                           filtered_file=str(file), prediction_file=str(prediction))
                lookup = (row["precursor_id"], row["mature_id"], row["mature_seq"],
                          row["original_precursor_seq"])
                try:
                    if row["strand"] not in ("+", "-"):
                        raise ValueError("链方向无效")
                    recover(row, index.get(lookup, []), args.coordinate_mode)
                    row["export_status"] = "MATCHED"
                except ValueError as error:
                    row.update(export_status="REVIEW", reason=str(error))
                rows.append(row)
    conflicts = [r for r in rows if r["export_status"] != "MATCHED"]
    write_tsv(out / "01_arms.tsv", COLS, rows)
    write_tsv(out / "01_conflicts.tsv", COLS, conflicts)
    print(f"01 导出：{len(rows)} 条逐文库调用；双臂匹配 {len(rows)-len(conflicts)}；待查 {len(conflicts)}")
    print(f"输出：{out}；另一臂为 P2 结构推定，不代表已有测序支持。")


if __name__ == "__main__":
    main()
