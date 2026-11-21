#!/usr/bin/env python3
"""01：收集四款软件各自的前体与候选臂；不跨软件归并。

输入：模块 04 的四款软件结果表、前体 FASTA 和 sRNAminer GFF。
输出：01_sources.tsv、01_p2_calls.tsv、01_srnaminer_calls.tsv。
坐标是基因组正向 1-based 闭区间；序列用转录方向的 DNA 字母表示。
arm1 沿用 ShortStack .mature、miRador 5p 优先、P2 代表调用、sRNAminer Mature_Seq。
此指定不是最终生物学成熟臂的确认；P2 全体原调用另存，不丢弃。
"""

import argparse
import re
from collections import defaultdict
from pathlib import Path

from consensus.common import SOURCE_COLS, dna, read_fasta, read_table, revcomp, write_tsv
from consensus.srnaminer import collect_srnaminer


HERE = Path(__file__).resolve().parents[1]  # 模块目录（本文件在 lib/）
DISCOVERY = HERE.parent / "04_discovery"
SS_HEADER = re.compile(r"([^:]+)::([^:]+):(\d+)-(\d+)\(([+-])\)")
SS_INTERVAL = re.compile(r"([^:]+):(\d+)-(\d+)")
MIR_NAME = re.compile(r"(candidate-\d+)(?:_\d+)?-(?:5p|3p)")
P2_FIELDS = ("unique_id", "candidate_id", "sample", "precursor_id", "chrom", "strand",
             "reported_precursor_pos", "coordinate_mode", "coordinate_shift_nt",
             "source_start", "source_end", "original_precursor_seq",
             "mature_start", "mature_end", "mature_seq", "other_start", "other_end",
             "other_seq", "verify_status")


def source(source_id, tool, original_id, chrom, strand, basis, reported=""):
    row = {column: "" for column in SOURCE_COLS}
    row.update(source_id=source_id, tool=tool, original_id=original_id,
               chrom=chrom, strand=strand, coordinate_basis=basis,
               reported_interval=reported)
    return row


def error(notes, message):
    notes.append(f"ERROR: {message}")


def reported_range(text, pattern):
    match = pattern.fullmatch(text)
    if not match:
        return None
    start, end = map(int, match.groups()[-2:])
    return (start, end) if 1 <= start <= end else None


def set_arms(row, arms):
    """arm1 保留初始 mature 指定，不按链或坐标大小重新排序。"""
    for number, (start, end, seq) in enumerate(arms[:2], 1):
        row[f"arm{number}_start"] = start
        row[f"arm{number}_end"] = end
        row[f"arm{number}_seq"] = seq


def source_fasta(upstream, snapshot, allow_snapshot):
    if upstream.is_file():
        return upstream, False
    if allow_snapshot and snapshot.is_file():
        return snapshot, True
    raise SystemExit(f"缺少本次运行的来源 FASTA：{upstream}；仅显式 --allow-snapshot 可使用 {snapshot}")


def collect_shortstack(rows, sequences, snapshot_used, exported_table_used=False):
    names = [row["Name"] for row in rows]
    if len(names) != len(set(names)):
        raise SystemExit("ShortStack 来源名称重复")
    output = []
    for number, item in enumerate(sorted(rows, key=lambda row: row["Name"]), 1):
        name = item["Name"]
        row = source(f"SS{number:06d}", "ShortStack", name, item["Chrom"],
                     item["Strand"], "REPORTED", item["Locus"])
        notes = ["INFO: 使用显式允许的 ShortStack FASTA 快照"] if snapshot_used else []
        if exported_table_used:
            notes.append("INFO: 使用预先导出的 MIRNA_56.tsv，而非本次 Results.txt")
        if item.get("MIRNA", "Y") != "Y":
            error(notes, "ShortStack 来源表包含 MIRNA 非 Y 记录")
        locus = SS_INTERVAL.fullmatch(item["Locus"])
        coords = reported_range(item["Locus"], SS_INTERVAL)
        if not coords:
            error(notes, "ShortStack Locus 不是有效区间")
        else:
            row["start"], row["end"] = coords
            if locus[1] != item["Chrom"]:
                error(notes, "ShortStack Locus 与 Chrom 不一致")
        precursor = sequences.get(name)
        header = SS_HEADER.fullmatch(precursor["header"]) if precursor else None
        if not header:
            error(notes, "缺少或无法解析 ShortStack 前体 FASTA")
        else:
            row["precursor_seq"] = precursor["seq"]
            if (header[1], header[2], int(header[3]), int(header[4]), header[5]) != (
                    name, item["Chrom"], row["start"], row["end"], item["Strand"]):
                error(notes, "ShortStack 前体 FASTA 标题与结果表坐标不一致")
        arms = []
        for suffix in (".mature", ".star"):
            call = sequences.get(name + suffix)
            arm = SS_HEADER.fullmatch(call["header"]) if call else None
            if not arm:
                error(notes, f"缺少或无法解析 ShortStack {suffix} FASTA")
                continue
            if (arm[1], arm[2], arm[5]) != (name + suffix, item["Chrom"], item["Strand"]):
                error(notes, f"ShortStack {suffix} FASTA 标题与结果表不一致")
            arms.append((int(arm[3]), int(arm[4]), call["seq"]))
        set_arms(row, arms)
        row["source_note"] = "; ".join(notes)
        output.append(row)
    return output


def collect_mirador(rows, sequences, snapshot_used):
    groups = defaultdict(list)
    for item in rows:
        match = MIR_NAME.fullmatch(item["miR Name"])
        base = match[1] if match else item["miR Name"]
        # 同一前体可能报告多对候选臂；按互指的双臂提案分开，不按名称压成一对。
        duplex = tuple(sorted(((item["miR Position"], dna(item["miR Sequence"])),
                               (item["Star Position"], dna(item["Star Sequence"])))))
        groups[base, item["Chr"], item["Strand"], duplex].append(item)
    output = []
    for number, (_, pair) in enumerate(sorted(groups.items()), 1):
        pair.sort(key=lambda item: (not item["miR Name"].endswith("-5p"),
                                    item["miR Name"]))
        chrom = pair[0]["Chr"]
        strand = {"w": "+", "c": "-"}.get(pair[0]["Strand"], "")
        original = ",".join(item["miR Name"] for item in pair)
        row = source(f"MR{number:06d}", "miRador", original, chrom, strand, "INFERRED")
        notes = ["INFO: arm1 是 miRador 初始输入顺序（5p 优先），不是生物学确认"]
        if snapshot_used:
            notes.append("INFO: 使用显式允许的 miRador FASTA 快照")
        if len(pair) != 2:
            error(notes, "miRador 候选不是两条臂")
        if any((item["Chr"], item["Strand"]) != (chrom, pair[0]["Strand"]) for item in pair):
            error(notes, "miRador 两条臂的染色体或链不一致")
        raw = [sequences.get(item["miR Name"]) for item in pair]
        if any(record is None for record in raw):
            error(notes, "miRador 缺少前体 FASTA")
        elif len({record["seq"] for record in raw}) != 1:
            error(notes, "miRador 两条臂给出不同前体序列")
        if raw and raw[0]:
            seq = raw[0]["seq"]
            row["precursor_seq"] = revcomp(seq) if strand == "-" else seq

        anchors, arms = [], []
        for item in pair:
            arm_seq = dna(item["miR Sequence"])
            try:
                start = int(item["miR Position"])
            except ValueError:
                error(notes, f"miRador 臂坐标无效：{item['miR Name']}")
                continue
            end = start + len(arm_seq) - 1
            arms.append((start, end, arm_seq))
            seq = row["precursor_seq"]
            if seq and strand in ("+", "-"):
                if seq.count(arm_seq) != 1:
                    error(notes, f"miRador 臂不能唯一定位到前体：{item['miR Name']}")
                    continue
                offset = seq.find(arm_seq)
                precursor_start = (start - offset if strand == "+" else
                                   end + offset - len(seq) + 1)
                anchors.append((precursor_start, precursor_start + len(seq) - 1))
        set_arms(row, arms)
        if len(pair) == 2:
            a, b = pair
            if ((a["Star Position"], dna(a["Star Sequence"])) !=
                    (b["miR Position"], dna(b["miR Sequence"])) or
                    (b["Star Position"], dna(b["Star Sequence"])) !=
                    (a["miR Position"], dna(a["miR Sequence"]))):
                error(notes, "miRador 双臂互指不一致")
        if len(anchors) == 2 and anchors[0] == anchors[1]:
            row["start"], row["end"] = anchors[0]
        else:
            error(notes, "miRador 两条臂不能推得同一前体边界")
        row["source_note"] = "; ".join(notes)
        output.append(row)
    return output


def p2_identity(row):
    """与上游的精确去重键相同；交换两臂标签不改变物理组合。"""
    fields = ("chrom", "strand", "source_start", "source_end", "original_precursor_seq")
    arms = tuple(sorted((row[f"{arm}_start"], row[f"{arm}_end"], row[f"{arm}_seq"])
                        for arm in ("mature", "other")))
    return tuple(row[field] for field in fields), arms


def collect_p2(unique, calls, path):
    """接入已去重的双臂组合，不重新预测、不重新选臂、不换算坐标。

    所有来源只包含原前体；统一的 10 nt 评分窗口由 04 首次生成。
    全部逐文库调用另存，避免唯一表的代表调用被误当作唯一文库来源。
    """
    if not unique or not calls:
        raise SystemExit("P2 唯一前体表或来源映射为空")
    if any("submitted_seq" in row for row in unique + calls):
        raise SystemExit("P2 输入仍含旧评分窗口；请先运行新版 P2 02/03，只导出原前体。")
    by_id = {item["unique_id"]: item for item in unique}
    candidate_ids = [call["candidate_id"] for call in calls]
    if ("" in by_id or "" in candidate_ids or len(by_id) != len(unique)
            or len(set(candidate_ids)) != len(calls)):
        raise SystemExit("P2 唯一编号或原调用编号为空/重复")
    groups = defaultdict(list)
    for call in calls:
        uid = call["unique_id"]
        if (uid not in by_id or call["verify_status"] != "VERIFIED"
                or p2_identity(call) != p2_identity(by_id[uid])):
            raise SystemExit(f"P2 两表不匹配：{uid} / {call['candidate_id']}")
        groups[uid].append(call)
    sources, calls_out = [], []
    for item in unique:
        uid, members = item["unique_id"], groups[item["unique_id"]]
        samples = ",".join(sorted({call["sample"] for call in members}))
        ids = ",".join(sorted(call["candidate_id"] for call in members))
        representative = next((r for r in members if r["candidate_id"] == item["candidate_id"]), None)
        if (not members or item["verify_status"] != "VERIFIED"
                or any(not item[f"{arm}_{part}"] for arm in ("mature", "other")
                       for part in ("start", "end", "seq"))
                or (item["samples"], item["sample_count"], item["call_count"], item["source_candidate_ids"])
                != (samples, str(len(set(samples.split(",")))), str(len(members)), ids)
                or representative is None
                or any(item[field] != representative[field] for field in P2_FIELDS)):
            raise SystemExit(f"P2 代表记录或来源统计不一致：{uid}")
        row = source(uid, "miRDeep-P2", ",".join(sorted({r['precursor_id'] for r in members})),
                     item["chrom"], item["strand"], "NORMALIZED", item["reported_precursor_pos"])
        row.update(start=item["source_start"], end=item["source_end"],
                   precursor_seq=item["original_precursor_seq"],
                   upstream_table=str(path.resolve()),
                   upstream_coordinate_mode=item["coordinate_mode"],
                   upstream_coordinate_shift_nt=item["coordinate_shift_nt"])
        for field in ("samples", "sample_count", "call_count", "source_candidate_ids"):
            row[field] = item[field]
        set_arms(row, [(item[f"{arm}_start"], item[f"{arm}_end"], item[f"{arm}_seq"])
                       for arm in ("mature", "other")])
        sources.append(row)
        calls_out.extend(dict(call, source_id=uid) for call in members)
    return sources, calls_out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=DISCOVERY)
    parser.add_argument("--outdir", type=Path, default=HERE / "results_v3")
    parser.add_argument("--allow-snapshot", action="store_true",
                        help="仅在上游 FASTA 缺失时允许使用模块内旧快照，并写入来源备注")
    args = parser.parse_args()
    sources_out = args.outdir / "01_sources.tsv"
    calls_out = args.outdir / "01_p2_calls.tsv"
    sr_calls_out = args.outdir / "01_srnaminer_calls.tsv"
    if any(path.exists() for path in (sources_out, calls_out, sr_calls_out)):
        parser.error(f"已有 01 输出，拒绝覆盖：{args.outdir}")
    ss_results = args.source_dir / "shortstack/results/run/Results.txt"
    ss_export = args.source_dir / "shortstack/results/MIRNA_56.tsv"
    ss_exported = not ss_results.is_file()
    ss = read_table(ss_export if ss_exported else ss_results, required=(
        "Name", "Chrom", "Strand", "Locus", "MIRNA"))
    ss = [row for row in ss if row["MIRNA"] == "Y"]
    mir = read_table(args.source_dir / "mirador/results/run/finalAnnotatedCandidates.csv",
                     delimiter=",", required=("miR Name", "Chr", "Strand", "miR Position",
                                               "miR Sequence", "Star Position", "Star Sequence"),
                     loose_last_column=True)
    p2_dir = args.source_dir / "mirdp2/05_prepare_precursors/results/deduplicated"
    p2_path = p2_dir / "03_unique_precursors.tsv"
    p2_unique = read_table(p2_path, required=P2_FIELDS + (
        "samples", "sample_count", "call_count", "source_candidate_ids"))
    p2_mapping = read_table(p2_dir / "03_source_map.tsv", required=P2_FIELDS)
    ss_path, ss_snapshot = source_fasta(args.source_dir / "shortstack/results/run/mir.fasta",
                                        HERE / "inputs/shortstack_mir.fasta", args.allow_snapshot)
    mir_path, mir_snapshot = source_fasta(args.source_dir / "mirador/results/run/precursors.fa",
                                          HERE / "inputs/mirador_precursors.fa", args.allow_snapshot)
    p2_sources, p2_calls = collect_p2(p2_unique, p2_mapping, p2_path)
    sr_sources, sr_calls = collect_srnaminer(args.source_dir / "srnaminer/results/collected")
    sources = (collect_shortstack(ss, read_fasta(ss_path, shortstack=True), ss_snapshot,
                                  ss_exported) +
               collect_mirador(mir, read_fasta(mir_path), mir_snapshot) + p2_sources + sr_sources)
    args.outdir.mkdir(parents=True, exist_ok=True)
    write_tsv(sources_out, SOURCE_COLS, sources)
    write_tsv(calls_out, ("source_id", *p2_mapping[0]), p2_calls)
    write_tsv(sr_calls_out, sr_calls[0], sr_calls)
    counts = {tool: sum(row["tool"] == tool for row in sources)
              for tool in ("ShortStack", "miRador", "miRDeep-P2", "sRNAminer")}
    print(f"01 收集 {len(sources)} 条来源前体：{counts}；P2 原始调用 {len(p2_calls)} 行")
    unmatched = sum(row["match_status"] == "NO_EXACT_VERSION" for row in sr_calls)
    print(f"sRNAminer 原始调用 {len(sr_calls)} 行；{unmatched} 行无当前前体版本的精确关联，原样保留")
    print(f"输出：{sources_out}、{calls_out}、{sr_calls_out}")


if __name__ == "__main__":
    main()
