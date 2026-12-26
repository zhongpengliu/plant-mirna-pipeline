"""09d 只叠加 08 的原判定，未入检验的序列保留 LOW，不重新计算显著性。"""
from pathlib import Path
from tables import rows, save, indexed
from integrate import PAIRS, group_by

DE = ("comparison numerator denominator scope status call log2FC shrunk_log2FC padj clean_call "
      "clean_shrunk_log2FC clean_padj depth_check all_S1_scales all_scales")
PRIORITY = {"UP", "DOWN"}


def by_contrast(data):
    out = {}
    for row in data:
        key = row["sequence_id"], row["comparison"]
        if key in out:
            raise ValueError(f"重复表达记录 {key}")
        out[key] = row
    return out


def expression(guides):
    main = by_contrast(rows("../08/08c/all.tsv"))
    depth = Path("../08/08d/all.tsv")
    stable = Path("../08/normalization/stability.tsv")
    clean = by_contrast(r for r in rows(depth) if r["scenario"] == "clean_depth") if depth.exists() else {}
    checks = by_contrast(rows(stable)) if stable.exists() else {}
    comps = {r["comparison"]: (r["numerator"], r["denominator"]) for r in main.values()}
    expected = {(q, c) for q, g in guides.items() for c in comps if g["scope"] == "TEST"}
    if not comps or main.keys() != expected or any(p.exists() and x.keys() != expected
                                                   for p, x in ((depth, clean), (stable, checks))):
        raise ValueError("08 比较、序列和 09a 检验范围不一致")
    for comp, (num, den) in comps.items():
        for q, g in guides.items():
            k = q, comp
            m, d, s = main.get(k, {}), clean.get(k, {}), checks.get(k, {})
            call = m.get("call", "LOW")
            if m and (m["grade"] != g["grade"] or m["sequence"] != g["sequence"]
                      or (m["numerator"], m["denominator"]) != (num, den)):
                raise ValueError(f"08 主表与 09 输入不一致 {k}")
            if (d and d["main_call"] != call) or (s and s["call"] != call):
                raise ValueError(f"敏感性结果没有对应主表 {k}")
            change = ""
            if d:
                if call in PRIORITY:
                    change = "KEPT" if d["call"] == call else "SENSITIVE"
                elif d["call"] in PRIORITY:
                    change = "CLEAN_ONLY"
            yield dict(sequence_id=q, grade=g["grade"], comparison=comp, numerator=num, denominator=den,
                       scope=g["scope"], status=m.get("status", "LOW"), call=call,
                       log2FC=m.get("log2FC", ""), shrunk_log2FC=m.get("shrunk_log2FC", ""),
                       padj=m.get("padj", ""), clean_call=d.get("call", ""),
                       clean_shrunk_log2FC=d.get("shrunk_log2FC", ""), clean_padj=d.get("padj", ""),
                       depth_check=change, all_S1_scales=s.get("all_S1_scales", ""),
                       all_scales=s.get("all_scales", ""))


def main():
    out = Path("09d")
    out.mkdir()
    guides = indexed(rows("09a/mirnas.tsv"), "sequence_id")
    counts = indexed(rows("09c/guides.tsv"), "sequence_id")
    if counts.keys() != guides.keys():
        raise ValueError("09c 未覆盖全部查询")
    pairs = group_by(rows("09c/pairs.tsv"), "sequence_id")
    expr = list(expression(guides))
    save(out / "guides_by_contrast.tsv", "sequence_id grade " + DE + " T1 T2 T3",
         (dict(r, **{t: counts[r["sequence_id"]][t] for t in ("T1", "T2", "T3")}) for r in expr))
    # 一条序列可对应多个基因。每个比较各保留一次，不把复制的 padj 当作新检验。
    annotated = []
    for row in expr:
        for p in pairs.get((row["sequence_id"],), []):
            if row["grade"] != p["grade"]:
                raise ValueError("09a 和 09c 的分层不一致")
            core = row["grade"] == "S1" and p["tier"] == "T1"
            if row["call"] not in PRIORITY:
                role = "CATALOG"
            elif core:
                role = "S1_PRIMARY"
            elif p["tier"] == "T3":
                role = "EXPLORATORY"
            elif row["grade"] == "S1":
                role = "S1_SINGLE"
            else:
                role = "S2_SUPPLEMENT"
            annotated.append(dict(p, **row, role=role,
                                  background=int(core and row["status"] == "OK")))
    save(out / "pairs_by_contrast.tsv", PAIRS + " " + DE + " role background", annotated)
    keep = [r for r in annotated if r["role"] != "CATALOG"]
    save(out / "priority.tsv", PAIRS + " " + DE + " role background", keep)
    summary = []
    for (comp, grade), block in group_by(expr, "comparison grade").items():
        for tier in ("T1","T2","T3"):
            x = [p for p in keep if (p["comparison"], p["grade"], p["tier"]) == (comp, grade, tier)]
            n = sum(r["call"] in PRIORITY for r in block)
            summary.append(dict(comparison=comp, grade=grade, tier=tier, de_guides=n,
                                hit_guides=len({p["sequence_id"] for p in x}), pairs=len(x),
                                genes=len({p["gene_id"] for p in x}),
                                top_shared=sum(int(p["top_shared"]) for p in x),
                                sensitive=sum(p["depth_check"] == "SENSITIVE" for p in x)))
    save(out / "summary.tsv", " ".join(summary[0]), summary)
    print("序列×比较", len(expr), "关系×比较", len(annotated), "差异关联", len(keep))


if __name__ == "__main__":
    main()
