"""09d 只叠加 08 的原判定，未入检验的序列保留 LOW，不重新计算显著性。"""
from collections import Counter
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
        if (row.get("call") not in {"UP","DOWN","FDR_ONLY","NS","UNTESTED","NO_SHRINK"} or
                any(not row.get(k) for k in ("status","log2FC","SE","padj","shrunk_log2FC"))):
            raise ValueError(f"08 的检验记录不全，未检验值应显式标记 NA {key}")
        if key in out:
            raise ValueError(f"重复表达记录 {key}")
        out[key] = row
    return out


def optional_table(path, expected, scenario=None):
    if not path.parent.exists() and not path.parent.is_symlink():
        return {}
    result = by_contrast(r for r in rows(path) if scenario is None or r["scenario"] == scenario)
    if result.keys() != expected:
        raise ValueError(f"{path} 的比较和序列未覆盖 08a 检验全集或有多余记录")
    return result


def check_sensitivity(key, main, depth, stable):
    fields = ("grade", "numerator", "denominator", "n_bh")
    copied = ("call", "status", "log2FC", "SE", "padj", "shrunk_log2FC")
    if depth:
        # clean_depth 另存的主分析字段中，收缩效应名为 main_shrunk。
        if (any(depth[f] != main[f] for f in fields) or
                any(depth["main_"+f] != main[f] for f in copied[:-1]) or
                depth["main_shrunk"] != main["shrunk_log2FC"]):
            raise ValueError(f"08d 的方向、检验分母或主分析值不符 {key}")
    if stable:
        if any(stable[f] != main[f] for f in ("grade", *copied)):
            raise ValueError(f"08g 与 08c 的分级或主分析值不符 {key}")
        s1, all_scales = stable["all_S1_scales"], stable["all_scales"]
        primary = main["call"] in PRIORITY
        if ((s1, all_scales) not in {("0","0"), ("1","0"), ("1","1")} or
                (s1 == "1" and not primary) or (all_scales == "1" and stable["clean_n"] != "1") or
                (depth and primary and stable["clean_n"] != str(int(main["call"] == depth["call"])))):
            raise ValueError(f"08g 稳定性标记与主分析或 Clean 对照矛盾 {key}")


def expression(guides):
    # 以预设比较为准。只从主结果推断会遗漏整组缺失的比较。
    contrasts = indexed(rows("../08/08a/contrasts.tsv"), "comparison")
    comps = {c: (r["numerator"], r["denominator"]) for c, r in contrasts.items()}
    if not comps or any(not a or not b or a == b or c != f"{a}_vs_{b}" for c,(a,b) in comps.items()):
        raise ValueError("08a 的比较名称或方向无效")
    expected = {(q, c) for q, g in guides.items() for c in comps if g["scope"] == "TEST"}
    sizes = Counter(g["grade"] for g in guides.values() if g["scope"] == "TEST")
    main = by_contrast(rows("../08/08c/all.tsv"))
    if not expected or main.keys() != expected:
        raise ValueError("08 比较、序列和 09a 检验范围不一致")
    clean = optional_table(Path("../08/08d/all.tsv"), expected, "clean_depth")
    checks = optional_table(Path("../08/normalization/stability.tsv"), expected)
    for comp, (num, den) in comps.items():
        for q, g in guides.items():
            k = q, comp
            m, d, s = main.get(k, {}), clean.get(k, {}), checks.get(k, {})
            call = m["call"] if m else "LOW"
            if m and (m["grade"] != g["grade"] or m["sequence"] != g["sequence"]
                      or int(m["n_bh"]) != sizes[g["grade"]]
                      or (m["numerator"], m["denominator"]) != (num, den)):
                raise ValueError(f"08 主表与 09 输入不一致 {k}")
            check_sensitivity(k, m, d, s)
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


def check_pairs(guides, counts, pairs):
    if counts.keys() != guides.keys() or any(q not in guides for q, in pairs):
        raise ValueError("09c 与 09a 的查询集合不符")
    for q, guide in guides.items():
        hits = pairs.get((q,), [])
        tiers = Counter(r["tier"] for r in hits)
        if (any(counts[q][k] != guide[k] for k in ("grade", "scope")) or
                set(tiers) - {"T1","T2","T3"} or
                any(tiers[t] != int(counts[q][t]) for t in ("T1","T2","T3")) or
                len({r["gene_id"] for r in hits}) != len(hits)):
            raise ValueError(f"09c 的分级、配对数或唯一性不符 {q}")


def role_and_background(row, tier):
    """09d 写入、11 回查同一套关系分层和可检验背景。"""
    core = row["grade"] == "S1" and tier == "T1"
    if row["call"] not in PRIORITY:
        role = "CATALOG"
    elif core:
        role = "S1_PRIMARY"
    elif tier == "T3":
        role = "EXPLORATORY"
    elif row["grade"] == "S1":
        role = "S1_SINGLE"
    else:
        role = "S2_SUPPLEMENT"
    return role, int(core and row["status"] == "OK")


def main():
    out = Path("09d")
    out.mkdir()
    guides = indexed(rows("09a/mirnas.tsv"), "sequence_id")
    counts = indexed(rows("09c/guides.tsv"), "sequence_id")
    pairs = group_by(rows("09c/pairs.tsv"), "sequence_id")
    check_pairs(guides, counts, pairs)
    expr = list(expression(guides))
    save(out / "guides_by_contrast.tsv", "sequence_id grade " + DE + " T1 T2 T3",
         (dict(r, **{t: counts[r["sequence_id"]][t] for t in ("T1", "T2", "T3")}) for r in expr))
    # 一条序列可对应多个基因。每个比较各保留一次，不把复制的 padj 当作新检验。
    annotated = []
    for row in expr:
        for p in pairs.get((row["sequence_id"],), []):
            if row["grade"] != p["grade"]:
                raise ValueError("09a 和 09c 的分层不一致")
            role, background = role_and_background(row, p["tier"])
            annotated.append(dict(p, **row, role=role, background=background))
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
