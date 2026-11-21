#!/usr/bin/env python3
"""06b：已知 miRNA 同源分级（miRBase / PmiREN）+ 最终 Tier（改进 H2 / M1）。

输入：
  06 results/final/representatives.tsv（mature_seq、other_seq、source_ids、tier_provisional、score_status）
  --contamination 可选 03b contamination_flags.tsv
  参考库：config.yaml homology.databases（默认 [mirbase, pmiren]）；读取与判定规则在 scripts/mirna_reference.py
          （miRBase 路径见 project.env；PmiREN 由本模块 setup.sh 安装到共享目录）。缺库即停止。
输出（--outdir，不覆盖）：homology_tiers.tsv、HOMOLOGY_SUMMARY.txt、complete.done

最终 Tier：
  Tier1：Pass + 非污染（03b=PASS 且已检查）+（≥2 软件共同预测 或 任一参考库 identical/family_conserved）
  Tier2：Pass + 非污染（或污染未检查）但未满足 Tier1
  Tier3：任一来源被 03b 标为 EXCLUDE_*（保留在表中，默认不进入正文/主定量）
"""
import argparse
import csv
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "scripts"))
import mirna_reference as ref  # noqa: E402


def fail(message):
    sys.exit(f"06b 同源分级停止：{message}")


def contamination(ids, flags):
    if not flags:
        return "NOT_CHECKED", ""
    src = [flags.get(i) for i in ids]
    families = ",".join(sorted({f for s in src if s for f in (s[2] or "").split(",") if f}))
    if any(s is None for s in src):
        return "PARTIAL", families
    bad = sorted({s[0] for s in src if s[0] != "PASS"})
    return (",".join(bad) if bad else ("PASS" if all(s[1] == "YES" for s in src) else "PASS_RFAM_ONLY")), families


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--representatives", type=Path, required=True)
    p.add_argument("--outdir", type=Path, required=True)
    p.add_argument("--contamination", type=Path)
    a = p.parse_args()
    if not a.representatives.is_file():
        fail(f"缺少 06 代表表：{a.representatives}")
    out_path, summary_path = a.outdir / "homology_tiers.tsv", a.outdir / "HOMOLOGY_SUMMARY.txt"
    for path in (out_path, summary_path):
        if path.exists():
            fail(f"已有输出，不覆盖：{path}")
    try:
        refs = ref.load()
    except (OSError, ValueError, KeyError) as error:
        fail(str(error))
    a.outdir.mkdir(parents=True, exist_ok=True)
    warnings, flags = [], {}
    if a.contamination and a.contamination.is_file():
        with a.contamination.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                flags[row["source_id"]] = (row["flag"], row.get("te_checked", "NO"), row.get("rfam_hit_family", ""))
    else:
        warnings.append("WARNING: 未找到 03b contamination_flags.tsv；所有代表最高只到 Tier2。")
    with a.representatives.open(newline="") as handle:
        reps = list(csv.DictReader(handle, delimiter="\t"))
    out, counts = [], {}
    for row in reps:
        hom = ref.annotate(row.get("mature_seq", ""), refs)
        other = ref.annotate(row["other_seq"], refs)["homology_class"] if row.get("other_seq") else ""
        contam, contam_families = contamination([i for i in row.get("source_ids", "").split(",") if i], flags)
        status = row.get("score_status", "Pass") or "Pass"
        if contam.startswith("EXCLUDE"):
            tier = "Tier3"
        elif status == "Pass" and contam == "PASS" and (row.get("tier_provisional") == "Tier1"
                                                         or hom["homology_class"] != "novel_candidate"):
            tier = "Tier1"
        else:
            tier = "Tier2" if status == "Pass" else "Tier3"
        counts[(hom["homology_class"], tier)] = counts.get((hom["homology_class"], tier), 0) + 1
        out.append(dict(final_name=row.get("final_name", ""), mature_seq=ref.dna(row.get("mature_seq", "")),
                        **hom, other_arm_homology_class=other, predicted_by=row.get("predicted_by", ""),
                        score_status=status, tier_provisional=row.get("tier_provisional", ""),
                        contamination_flag=contam, contamination_rfam_families=contam_families, tier=tier))
    fields = list(out[0]) if out else ["final_name", "homology_class", "tier"]
    with out_path.open("x", newline="") as handle:
        w = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    lines = ref.summary_lines(refs) + [f"representatives\t{len(reps)}"]
    lines += [f"count\t{k}\t{t}\t{v}" for (k, t), v in sorted(counts.items())] + warnings
    summary_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    (a.outdir / "complete.done").write_text("homology_and_tier_annotated\n")
    print(f"06b 完成：{len(reps)} 条代表（{'+'.join(r.db for r in refs)}）→ {out_path}")


if __name__ == "__main__":
    main()
