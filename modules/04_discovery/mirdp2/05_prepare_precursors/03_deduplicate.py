#!/usr/bin/env python3
"""跨文库精确去重，不合并不同边界，也不判定 miRNA 身份。

输入：results/02_precursors.tsv。
输出：results/deduplicated/ 中的唯一原前体表、完整来源表及原序列 FASTA。
同组必须同染色体、同链、同原前体、同双臂；这里没有评分窗口。
双臂不按 mature/star 标签区分：同一双臂交换标签仍是同一组合。
"""
from collections import defaultdict
from common import HERE, read_tsv, write_tsv, unused


def identity(row):
    """精确匹配；不允许坐标偏移、序列错配或前体边界差异。"""
    arms = tuple(sorted((
        (int(row["mature_start"]), int(row["mature_end"]), row["mature_seq"]),
        (int(row["other_start"]), int(row["other_end"]), row["other_seq"]),
    )))
    fields = ("chrom", "strand", "source_start", "source_end", "original_precursor_seq")
    return tuple(row[f] for f in fields), arms


def main():
    rows = read_tsv(HERE / "results/02_precursors.tsv")
    if not rows:
        raise SystemExit("输入表为空")
    if "verify_status" not in rows[0] or "submitted_seq" in rows[0]:
        raise SystemExit("这是旧版评分窗口表；请先运行新版 02_verify_precursors.py，生成原前体核验表。")
    groups = defaultdict(list)
    skipped = 0
    for row in rows:
        if row["verify_status"] == "VERIFIED":
            groups[identity(row)].append(row)
        else:
            skipped += 1
    if not groups:
        raise SystemExit("没有可导出的前体；请查看 02_conflicts.tsv")

    out = HERE / "results/deduplicated"
    names = ("03_unique_precursors.tsv", "03_source_map.tsv",
             "precursors.fa", "arms.fa")
    unused([out / name for name in names])
    out.mkdir(parents=True, exist_ok=True)
    unique, mapping = [], []
    # 按原调用编号排序，保证相同输入重复处理得到相同编号。
    ordered = sorted(groups.values(), key=lambda g: min(r["candidate_id"] for r in g))
    for number, members in enumerate(ordered, 1):
        members.sort(key=lambda r: r["candidate_id"])
        uid = f"P2U{number:06d}"
        representative = dict(members[0])
        representative.update(
            unique_id=uid,
            samples=",".join(sorted({r["sample"] for r in members})),
            sample_count=len({r["sample"] for r in members}),
            call_count=len(members),
            source_candidate_ids=",".join(r["candidate_id"] for r in members),
        )
        unique.append(representative)
        mapping.extend(dict(r, unique_id=uid) for r in members)

    added = ["unique_id", "samples", "sample_count", "call_count", "source_candidate_ids"]
    write_tsv(out / names[0], added + list(rows[0]), unique)
    write_tsv(out / names[1], ["unique_id"] + list(rows[0]), mapping)
    with (out / names[2]).open("x") as hairpin, (out / names[3]).open("x") as mature:
        for row in unique:
            uid = row["unique_id"]
            hairpin.write(f">{uid}\n{row['original_precursor_seq']}\n")
            mature.write(f">{uid}\n{row['mature_seq']}\n")
            mature.write(f">{uid}.star\n{row['other_seq']}\n")
    print(f"精确去重：{len(mapping)} 条已核验调用 → {len(unique)} 条唯一原前体＋双臂组合")
    print(f"未导出待查调用：{skipped}；全部已核验来源保留在 03_source_map.tsv")
    print(f"输出：{out}")
    print("仅去重，不认定 miRNA；成熟臂标签沿用组内最早调用，不按通过率挑选。")


if __name__ == "__main__":
    main()
