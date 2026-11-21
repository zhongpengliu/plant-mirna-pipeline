#!/usr/bin/env python3
"""使用 07 的全部完整成熟序列及原编号，保留每条序列对应的前体和双臂来源。"""

import argparse
import csv
import shutil
from pathlib import Path


def require(condition, message):
    if not condition:
        raise SystemExit(message)


def table(path, fields):
    require(path.is_file(), f"缺少输入：{path}")
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        require(set(fields) <= set(reader.fieldnames or []), f"输入表缺列：{path}")
        rows = list(reader)
    require(rows and all(None not in r and None not in r.values() for r in rows), f"表格为空或列数不符：{path}")
    return rows


def fasta(path):
    require(path.is_file(), f"缺少输入：{path}")
    records, name = {}, None
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].strip()
                require(name and not any(c.isspace() for c in name) and name not in records,
                        f"FASTA 名称为空、重复或含空白：{path}")
                records[name] = ""
            elif line.strip():
                require(name is not None, f"FASTA 序列缺少标题：{path}")
                records[name] += line.strip().upper().replace("U", "T")
    require(records and all(records.values()), f"FASTA 为空或存在空序列：{path}")
    return records


def prepare(quant, validation, out):
    features = table(quant / "mature_features.tsv", ("mature_id", "sequence", "length_nt"))
    arms = table(quant / "arm_map.tsv", ("mature_id", "precursor_id", "arm_id", "role", "sequence",
                                          "chrom", "strand", "genomic_start", "genomic_end"))
    counts = table(quant / "mature_counts.tsv", ("mature_id",))
    sequences = fasta(quant / "mature.fa")
    require(len({r["mature_id"] for r in features}) == len(features), "07 成熟序列编号重复")
    require(set(sequences) == {r["mature_id"] for r in features} == {r["mature_id"] for r in counts},
            "07 FASTA、序列说明表和计数矩阵的编号不一致")
    require(len(set(sequences.values())) == len(sequences), "07 输入仍存在相同成熟序列的重复条目")
    for row in features:
        seq = row["sequence"].upper().replace("U", "T")
        require(sequences[row["mature_id"]] == seq and set(seq) <= set("ACGT")
                and len(seq) == int(row["length_nt"]), f"成熟序列/长度不一致：{row['mature_id']}")
    require({r["mature_id"] for r in arms} == set(sequences), "07 来源表缺少成熟序列单位")
    require(len({r["arm_id"] for r in arms}) == len(arms), "07 臂编号重复")

    # 避免 06 已经重跑、07 却仍使用上一轮参考；按真实来源角色逐臂核对。
    representatives = table(validation / "representatives.tsv", ("final_name", "chrom", "strand",
                            "mature_seq", "mature_start", "mature_end", "other_seq", "other_start", "other_end"))
    official = {role: fasta(validation / file) for role, file in
                (("mature", "mature.fa"), ("other", "other_arm.fa"))}
    names = {r["final_name"] for r in representatives}
    require(len(names) == len(representatives) and all(set(v) == names for v in official.values()),
            "06 代表表与双臂 FASTA 的编号不一致")
    expected = {}
    for row in representatives:
        for role in official:
            seq = row[f"{role}_seq"].upper().replace("U", "T")
            require(official[role][row["final_name"]] == seq, "06 双臂表格与 FASTA 序列不一致")
            expected[row["final_name"], role] = (seq, row["chrom"], row["strand"],
                                                   int(row[f"{role}_start"]), int(row[f"{role}_end"]))
    observed = {}
    for arm in arms:
        key = arm["precursor_id"], arm["role"]
        require(key not in observed, f"07 同一前体角色重复：{key}")
        observed[key] = (arm["sequence"].upper().replace("U", "T"), arm["chrom"], arm["strand"],
                         int(arm["genomic_start"]), int(arm["genomic_end"]))
        require(observed[key][0] == sequences[arm["mature_id"]], f"07 来源臂与成熟单位序列不一致：{key}")
    require(observed == expected, "06 与 07 的双臂参考不是同一轮；请先更新模块 07")

    # 序列供预测软件读取；对应表供来源追溯，分目录保存。
    sequence_dir, table_dir = out / "sequences", out / "tables"
    for folder in (sequence_dir, table_dir):
        folder.mkdir(parents=True, exist_ok=True)
    (sequence_dir / "mature.fa").write_text("".join(f">{name}\n{seq}\n" for name, seq in sequences.items()))
    shutil.copyfile(quant / "mature_features.tsv", table_dir / "mature_features.tsv")
    shutil.copyfile(quant / "arm_map.tsv", table_dir / "mature_source_map.tsv")
    print(f"全部成熟序列：{len(sequences)}；来源臂：{len(arms)}；前体：{len(names)}", flush=True)
    print(f"成熟序列输入：{sequence_dir / 'mature.fa'}；沿用 07 编号，未按表达量或差异筛选。", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quant-dir", type=Path, required=True)
    parser.add_argument("--validation-dir", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    prepare(args.quant_dir.resolve(), args.validation_dir.resolve(), args.outdir.resolve())
