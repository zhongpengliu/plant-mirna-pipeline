#!/usr/bin/env python3
"""03：按基因组位置和候选双臂归并来源前体，不判定 miRNA 身份。"""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]  # 模块目录（本文件在 lib/）
RESULTS = HERE / "results_v3"


def read_verified(path):
    if not path.is_file():
        raise SystemExit(f"缺少输入：{path}")
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        needed = {"source_id", "tool", "original_id", "chrom", "strand", "start", "end",
                  "precursor_seq", "arm1_start", "arm1_end", "arm1_seq", "arm2_start",
                  "arm2_end", "arm2_seq", "verify_status"}
        if not needed <= set(reader.fieldnames or []):
            raise SystemExit(f"输入缺列：{path}；缺少 {sorted(needed - set(reader.fieldnames or []))}")
        rows = list(reader)
    if len({r["source_id"] for r in rows}) != len(rows):
        raise SystemExit("source_id 重复")
    verified = [r for r in rows if r["verify_status"] == "VERIFIED"]
    if any(len(arms(r)) not in (1, 2) for r in verified):
        raise SystemExit("已核验记录缺少候选臂；请检查 02_verified.tsv")
    return verified


def arms(row):
    return [(int(row[f"arm{i}_start"]), int(row[f"arm{i}_end"]))
            for i in (1, 2) if row[f"arm{i}_start"]]


def near(x, y):
    """同臂左右端点各允许 1 nt 的项目归并容差。"""
    return abs(x[0] - y[0]) <= 1 and abs(x[1] - y[1]) <= 1


def compare(a, b):
    # start/end 始终是原预测前体；submitted_* 含新增侧翼，绝不用于归并。
    if (a["chrom"], a["strand"]) != (b["chrom"], b["strand"]):
        return False, "不同染色体或链"
    if max(int(a["start"]), int(b["start"])) > min(int(a["end"]), int(b["end"])):
        return False, "前体区间不重叠"
    x, y = arms(a), arms(b)
    if len(x) == len(y) == 2:
        # 不要求两款软件把同一臂都称为 mature；只比较物理坐标。
        same = all(near(p, q) for p, q in zip(x, y))
        swapped = near(x[0], y[1]) and near(x[1], y[0])
        return ((True, "两臂端点均相符") if same or swapped
                else (False, "双臂位置不一致"))
    if len(x) == len(y) == 1:
        key = lambda r: (r["start"], r["end"], r["precursor_seq"], r["arm1_start"],
                         r["arm1_end"], r["arm1_seq"])
        return ((True, "单臂来源完全相同") if key(a) == key(b)
                else (False, "两个单臂来源不足以互证"))
    if len(x) == 1 and len(y) == 2:
        single, dual = a, b
    elif len(y) == 1 and len(x) == 2:
        single, dual = b, a
    else:
        return False, "缺少可比对的候选臂"
    one, both = arms(single)[0], arms(dual)
    covers = (int(single["start"]) <= min(p[0] for p in both)
              and int(single["end"]) >= max(p[1] for p in both))
    if covers and any(near(one, p) for p in both):
        return True, "单臂相符且前体覆盖双臂锚点"
    return False, "单臂不符或其前体未覆盖双臂锚点"


def group_sources(rows):
    """双臂先成组；单臂只能接到唯一兼容的双臂组。"""
    groups = []
    for row in sorted((r for r in rows if len(arms(r)) == 2), key=lambda r: r["source_id"]):
        compatible = [g for g in groups if all(compare(row, member)[0] for member in g)]
        if len(compatible) == 1:
            compatible[0].append(row)
        else:
            # 多个可接组未必彼此兼容，不能用新记录作传递桥梁。
            groups.append([row])
    orphan = []
    for row in sorted((r for r in rows if len(arms(r)) == 1), key=lambda r: r["source_id"]):
        # 已有双臂锚点时，单臂只需与组内每条双臂相符；两个单臂可位于不同臂。
        compatible = [g for g in groups if all(compare(row, member)[0]
                                               for member in g if len(arms(member)) == 2)]
        (compatible[0] if len(compatible) == 1 else orphan).append(row)
    identical = defaultdict(list)
    for row in orphan:
        key = (row["chrom"], row["strand"], row["start"], row["end"],
               row["precursor_seq"], row["arm1_start"], row["arm1_end"], row["arm1_seq"])
        identical[key].append(row)
    groups.extend(identical.values())
    groups.sort(key=lambda g: (g[0]["chrom"], min(int(r["start"]) for r in g),
                               g[0]["strand"], min(r["source_id"] for r in g)))
    return groups


def write_tsv(path, fields, rows):
    with path.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(source, outdir):
    rows = read_verified(source)
    groups = group_sources(rows)
    loci, members, pairs, assignment = [], [], [], {}
    for n, group in enumerate(groups, 1):
        locus_id = f"locus_{n:04d}"
        group.sort(key=lambda r: r["source_id"])
        loci.append({"locus_id": locus_id, "chrom": group[0]["chrom"],
                     "strand": group[0]["strand"],
                     "span_start": min(int(r["start"]) for r in group),
                     "span_end": max(int(r["end"]) for r in group),
                     "source_count": len(group),
                     "tools": ",".join(sorted({r["tool"] for r in group})),
                     "source_ids": ",".join(r["source_id"] for r in group)})
        for row in group:
            assignment[row["source_id"]] = locus_id
            members.append({"locus_id": locus_id, "source_id": row["source_id"],
                            "tool": row["tool"], "original_id": row["original_id"],
                            "chrom": row["chrom"], "strand": row["strand"],
                            "source_start": row["start"], "source_end": row["end"],
                            "arm1_start": row["arm1_start"], "arm1_end": row["arm1_end"],
                            "arm2_start": row["arm2_start"], "arm2_end": row["arm2_end"],
                            "samples": row.get("samples", "")})
    # 审计只列同染色体、同链、区间重叠的来源配对。
    by_place = defaultdict(list)
    for row in rows:
        by_place[row["chrom"], row["strand"]].append(row)
    for place_rows in by_place.values():
        place_rows.sort(key=lambda r: (int(r["start"]), r["source_id"]))
        for i, left in enumerate(place_rows):
            for right in place_rows[i + 1:]:
                if int(right["start"]) > int(left["end"]):
                    break
                yes, reason = compare(left, right)
                pairs.append({"source_a": left["source_id"], "source_b": right["source_id"],
                              "link_allowed": "YES" if yes else "NO",
                              "same_locus": "YES" if assignment[left["source_id"]] == assignment[right["source_id"]] else "NO",
                              "reason": reason})
    outdir.mkdir(parents=True, exist_ok=True)
    outputs = ("03_loci.tsv", "03_locus_members.tsv", "03_pair_decisions.tsv")
    if any((outdir / name).exists() for name in outputs):
        raise SystemExit(f"03 输出已存在，不覆盖：{outdir}")
    write_tsv(outdir / outputs[0], ("locus_id", "chrom", "strand", "span_start", "span_end",
                                   "source_count", "tools", "source_ids"), loci)
    write_tsv(outdir / outputs[1], ("locus_id", "source_id", "tool", "original_id", "chrom",
                                   "strand", "source_start", "source_end", "arm1_start",
                                   "arm1_end", "arm2_start", "arm2_end", "samples"), members)
    write_tsv(outdir / outputs[2], ("source_a", "source_b", "link_allowed", "same_locus", "reason"), pairs)
    print(f"03 完成：{len(rows)} 条坐标已核验来源 → {len(groups)} 个暂定基因组位点")
    print("来源前体边界逐条保留；此步不判定 miRNA 身份。")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, default=RESULTS)
    args = parser.parse_args()
    run(args.results_dir / "02_verified.tsv", args.results_dir)


if __name__ == "__main__":
    main()
