#!/usr/bin/env python3
"""保守归并精确靶位点，再汇总成熟序列—转录本组合；不按支持数筛除。"""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

from _shared import ROOT, TOOLS, FIELDS, rows, sha256, write_table


HOMOLOGY_FIELDS = ("homology_class", "best_hit", "hit_family",
                   "pmiren_family_target_species", "pmiren_family_degradome_species")


def ordered_tools(values):
    return ";".join(tool for tool in TOOLS if tool in values)


def run(root):
    out = root / "modules/_09_tier12_20261119/03_integrate/results"
    evidence = out / "evidence/predictions.tsv"
    manifest = json.loads((out / "normalization.json").read_text())
    if sha256(evidence) != manifest["predictions_sha256"]:
        raise ValueError("标准化表与 01 记录不一致，请先运行本步骤总入口")
    for name, digest in manifest["source_sha256"].items():
        if sha256(name) != digest:
            raise ValueError(f"来源文件内容已变化，需要重新标准化：{name}")
    prediction = root / "modules/_09_tier12_20261119/02_predict"
    for name, relative in (("mature.fa", "sequences/mature.fa"),
                           ("transcripts.fa", "sequences/transcripts.fa"), ("id_map.tsv", "id_map.tsv")):
        path = str(prediction / "inputs" / relative)
        if manifest["source_sha256"].get(path) != manifest["input_sha256"][name]:
            raise ValueError("当前输入与预测输入指纹不同，需要重新标准化")
    for name, (size, modified) in manifest["source_files"].items():
        path = Path(name)
        if (path.stat().st_size, path.stat().st_mtime_ns) != (size, modified):
            raise ValueError(f"来源预测已变化，需要重新标准化：{path}")
    sites = {}
    for row in rows(evidence, FIELDS):
        if row["support_eligible"] != "YES":
            continue  # 这些行完整保留在 evidence/review.tsv，不静默删除。
        key = (row["mature_id"], row["transcript_id"], row["strand"], int(row["target_start"]), int(row["target_end"]))
        if key not in sites:
            sites[key] = dict(row=row, scores=defaultdict(set), count=0)
        sites[key]["scores"][row["tool"]].add(row["raw_score"])
        sites[key]["count"] += 1
    # 01 的已知 miRNA 注释（06b 同一参考库）：只作注释列，不参与筛选；旧版 01 结果无此表时留空。
    homology_path = root / "modules/_09_tier12_20261119/01_prepare_inputs/results/tables/mature_homology.tsv"
    homology = {r["id"]: r for r in rows(homology_path, ("id", "homology_class"))} if homology_path.is_file() else {}
    site_rows, pairs = [], {}
    for key, item in sorted(sites.items()):
        original, scores = item["row"], item["scores"]
        row = {name: original[name] for name in ("mature_id", "transcript_id", "gene_id", "gene_mapping",
                                                 "strand", "target_start", "target_end", "target_sequence")}
        row.update(n_tools=len(scores), tools=ordered_tools(scores), n_predictions=item["count"])
        # 改进 M3：证据层级；降解组层级由 10/05 在切割表中补充（degradome_cat0_1 等）。
        row["evidence_tier"] = "multi_tool" if len(scores) >= 2 else "prediction_only"
        row.update({tool + "_scores": ";".join(sorted(scores.get(tool, ()), key=float)) for tool in TOOLS})
        site_rows.append(row)
        pair = pairs.setdefault(key[:2], dict(gene_id=row["gene_id"], gene_mapping=row["gene_mapping"],
                                             tools=set(), sites=0, predictions=0))
        pair["tools"].update(tool for tool in scores if scores[tool])
        pair["sites"] += 1
        pair["predictions"] += item["count"]
    pair_rows = [dict(mature_id=mature, transcript_id=transcript, gene_id=item["gene_id"],
                      gene_mapping=item["gene_mapping"], n_tools=len(item["tools"]), tools=ordered_tools(item["tools"]),
                      n_sites=item["sites"], n_predictions=item["predictions"],
                      evidence_tier="multi_tool" if len(item["tools"]) >= 2 else "prediction_only",
                      **{f: homology.get(mature, {}).get(f, "") for f in HOMOLOGY_FIELDS})
                 for (mature, transcript), item in sorted(pairs.items())]
    site_fields = ("mature_id", "transcript_id", "gene_id", "gene_mapping", "strand", "target_start",
                   "target_end", "target_sequence", "n_tools", "tools", "n_predictions", "evidence_tier",
                   *(tool + "_scores" for tool in TOOLS))
    pair_fields = ("mature_id", "transcript_id", "gene_id", "gene_mapping", "n_tools", "tools", "n_sites", "n_predictions",
                   "evidence_tier", *HOMOLOGY_FIELDS)
    write_table(out / "final/target_sites.tsv", site_fields, site_rows)
    write_table(out / "final/target_pairs.tsv", pair_fields, pair_rows)
    lines = [f"成熟序列输入：{manifest['mature_count']}", f"转录本输入：{manifest['transcript_count']}"]
    for tool, counts in manifest["counts"].items():
        lines.append(f"{tool}：原记录 {counts.get('records', 0)}；可统计支持 {counts.get('eligible', 0)}；待查/风险 {counts.get('records', 0)-counts.get('eligible', 0)}")
    lines.extend((f"精确区间靶位点：{len(site_rows)}", f"成熟序列—转录本组合：{len(pair_rows)}"))
    for title, records in (("位点", site_rows), ("组合", pair_rows)):
        lines.extend(f"{title}由 {n} 款软件支持：{count}" for n, count in sorted(Counter(r["n_tools"] for r in records).items()))
    if homology:
        lines.append("组合表附 01 的已知 miRNA 注释（homology_class、hit_family；PmiREN 中该家族有靶基因/降解组记录的物种数），仅作旁证。")
    lines.append("位点要求起止坐标完全相同；组合支持不等于同一结合位置。未取交集、未筛差异、未将异构体合并为基因。")
    lines.append("非ACGT或坐标/序列待查记录仅保留为证据，不计入 final 的支持；软件数不是实验证据或独立投票。")
    (out / "SUMMARY.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines), flush=True)
    print(f"03 整合完成：{out / 'final'}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-dir", type=Path, default=ROOT)
    args = parser.parse_args()
    try:
        run(args.project_dir.resolve())
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"09/03 归并停止：{error}\n")
