#!/usr/bin/env python3
"""将 09/01 全量准备结果裁成集合 A 的 157 条纯 Tier1/2 序列，不改官方 07/06/09。"""
from __future__ import print_function
import argparse
import csv
import hashlib
import shutil
from pathlib import Path


def require(cond, msg):
    if not cond:
        raise SystemExit("09/01 过滤停止：" + msg)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        rows = list(reader)
    require(fields and len(fields) == len(set(fields)), "表头缺列或重复：%s" % path)
    return fields, rows


def write_tsv(path, fields, rows):
    tmp = path.with_suffix(path.suffix + ".partial")
    with tmp.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def read_fasta(path):
    records, name = {}, None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].strip()
            require(name and name not in records, "FASTA 编号重复或非法：%s" % name)
            records[name] = []
        elif line.strip():
            require(name is not None, "FASTA 缺少标题")
            records[name].append(line.strip())
    return {k: "".join(v) for k, v in records.items()}


def write_fasta(path, records, order):
    tmp = path.with_suffix(path.suffix + ".partial")
    tmp.write_text("".join(">%s\n%s\n" % (name, records[name]) for name in order))
    tmp.replace(path)


def id_field(fields, rows, expected):
    for key in ("mature_id", "query_id", "sequence_unit_id", "feature_id", "name"):
        if key in fields and {r[key] for r in rows} >= expected:
            return key
    # if table is already a subset or superset with a plausible column
    for key in fields:
        values = {r[key] for r in rows}
        if expected <= values:
            return key
    raise SystemExit("09/01 过滤停止：找不到成熟序列编号列：%s 列=%s" % (rows and list(rows[0].items())[:4], fields))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--staging", type=Path, required=True)
    parser.add_argument("--members", type=Path, required=True)
    parser.add_argument("--features", type=Path, required=True)
    parser.add_argument("--expected-n", type=int, default=157)
    args = parser.parse_args()
    staging = args.staging.resolve()
    fields, members = read_tsv(args.members)
    require("mature_id" in fields, "成员表缺少 mature_id")
    keep = [r["mature_id"] for r in members]
    keep_set = set(keep)
    require(len(keep) == len(keep_set) == args.expected_n, "成员数不是 %s：%s" % (args.expected_n, len(keep)))
    if "kind" in fields:
        require(all(r.get("kind") == "PURE_TIER12" for r in members), "成员不是纯 Tier1/2")
    require(not any("SEQ000129" in i or "SEQ000194" in i for i in keep_set), "主集误含共享序列")
    feat_fields, features = read_tsv(args.features)
    require("feature_id" in feat_fields and "sequence_unit_id" in feat_fields, "08 features 缺列")
    feat_ids = {r["feature_id"] for r in features}
    require(feat_ids == keep_set and all(r["feature_id"] == r["sequence_unit_id"] for r in features),
            "08 集合 A 的 features 与成员表不一致")

    fasta_path = staging / "sequences" / "mature.fa"
    sequences = read_fasta(fasta_path)
    missing = keep_set - set(sequences)
    extra_ok = set(sequences) - keep_set
    require(not missing, "全量 mature.fa 缺少主集编号，例如 %s" % sorted(missing)[:5])
    require(len(extra_ok) >= 1, "输入成熟序列未多于 157 条，请确认跑的是全量 07")
    # 保持成员表顺序
    filtered = {name: sequences[name] for name in keep}
    require(len(set(filtered.values())) == len(filtered), "过滤后仍有重复序列")
    write_fasta(fasta_path, filtered, keep)

    tables = staging / "tables"
    for name in ("mature_features.tsv", "mature_source_map.tsv", "mature_homology.tsv"):
        path = tables / name
        require(path.is_file(), "缺少表：%s" % path)
        fields, rows = read_tsv(path)
        key = id_field(fields, rows, keep_set)
        kept = [r for r in rows if r[key] in keep_set]
        require({r[key] for r in kept} == keep_set, "%s 未能覆盖全部 157 条（列 %s）" % (name, key))
        write_tsv(path, fields, kept)
        print("过滤 %s：%s -> %s 行，按列 %s" % (name, len(rows), len(kept), key))

    summary = staging / "SUMMARY.txt"
    require(summary.is_file(), "缺少 SUMMARY.txt")
    text = summary.read_text()
    note = (
        "\n本目录为独立主分析 09/01：先按官方 07 全量 244 条做一致性核对，再裁成集合 A 的 157 条纯 Tier1/2 序列。"
        "转录本未裁剪。共享序列未纳入。官方 09/01 结果目录未写入。\n"
    )
    if "独立主分析 09/01" not in text:
        summary.write_text(text.rstrip() + note)
    print("09/01 已裁成 %s 条成熟序列；来源臂表已同步过滤。" % args.expected_n)


if __name__ == "__main__":
    main()
