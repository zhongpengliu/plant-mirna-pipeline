"""11b/11c 共同核对 08–10 的设计、降解库和切割记录。仅使用本批输入。"""
from collections import Counter, defaultdict
from pathlib import Path
import re
import sys
sys.path.insert(0, "../09")
from tables import rows, indexed, joined


def check_design(catalog, guides):
    samples = indexed(rows("../08/08a/samples.tsv"), "sample")
    groups = {r["group"] for r in samples.values()}
    contrasts = indexed(rows("../08/08a/contrasts.tsv"), "comparison")
    missing = {(c,q) for c in contrasts for q in catalog}
    for row in guides:
        c, q = row["comparison"], row["sequence_id"]
        a, b = row["numerator"], row["denominator"]
        if ((c,q) not in missing or a == b or not {a,b} <= groups
                or (a,b) != (contrasts[c]["numerator"],contrasts[c]["denominator"])
                or any(row[k] != catalog[q][k] for k in ("grade","scope"))):
            raise ValueError(f"09d 的查询或比较与 08a、09a 不符或重复 {c} {q}")
        missing.remove((c,q))
    if not catalog or not contrasts or missing:
        raise ValueError("09d 未覆盖 08a 比较 × 09a 查询")
    return groups


def checked_cleavage(catalog, groups):
    # 可缺部分组，也可有本次比较未用到的组。登记的每个库都要有汇总，即使零命中。
    root = Path("../10/10e")
    libs = indexed(rows("../10/libraries.tsv"), "library")
    summary = indexed(rows(root/"summary.tsv"), "library")
    if not libs or libs.keys() != summary.keys():
        raise ValueError("10e 文库清单与 libraries.tsv 不符")
    for lib, row in summary.items():
        if row["group"] not in groups or any(row[k] != libs[lib][k] for k in ("group","umi","structure","adapter")):
            raise ValueError(f"{lib} 降解库分组或建库信息与 08a、10 不符")

    # 一个键的候选须覆盖 09c 精确预测与 10e 额外命中的并集，不能因缺行变成单一候选。
    possible = defaultdict(set)
    anchors = {}
    for r in rows("../09/09c/sites.tsv"):
        if r["anchor"]:
            q, key = r["sequence_id"], r["genomic_bond"]
            possible[key].add(q)
            anchors[q,r["transcript_id"],r["anchor"]] = (r["gene_id"],key,r["tier"])
    evidence = list(rows(root/"degradome_evidence.tsv"))
    observed = Counter()
    seen = set()
    for r in evidence:
        lib, q, key = r["library"],r["sequence_id"],r["genomic_bond"]
        ident = lib, r["record_id"]
        if (lib not in libs or not ident[1] or ident in seen
                or any(r[k] != libs[lib][k] for k in ("group","umi","structure"))):
            raise ValueError(f"10e 文库、分组或记录编号异常 {ident}")
        seen.add(ident)
        observed[lib] += 1
        seq = re.sub("[^ACGTU]","",r["duplex"].split(" / ")[0]).replace("U","T")
        if q not in catalog or (r["grade"],seq) != (catalog[q]["grade"],catalog[q]["sequence"]):
            raise ValueError(f"10e 成熟序列与 09a 不符 {ident}")
        anchor = anchors.get((q,r["transcript_id"],r["position"]))
        if anchor or r["match"] in ("T1","T2"):
            if anchor != (r["gene_id"],key,r["match"]):
                raise ValueError(f"10e 命中与 09c 切割键不符 {ident}")
        possible[key].add(q)
    if any(observed[lib] != int(r["records"]) for lib,r in summary.items()):
        raise ValueError("10e 逐库证据行数与汇总不符")
    expected = {(key,q) for key,qs in possible.items() for q in qs}
    assignments = {}
    for r in rows(root/"cleavage_candidates.tsv"):
        key, q = r["genomic_bond"], r["sequence_id"]
        if ((key,q) not in expected or q not in catalog or r["competitors"] != joined(possible[key]-{q})
                or any(r[k] != catalog[q][k] for k in ("grade","scope","families"))):
            raise ValueError(f"10e 候选冲突或重复 {key} {q}")
        valid = ("UNIQUE_QUERY",) if len(possible[key])==1 else ("SHARED_SET","SHARED_FAMILY")
        if r["assignment"] not in valid or assignments.setdefault(key,r["assignment"]) != r["assignment"]:
            raise ValueError(f"10e 的切割键归属与候选集合不符 {key}")
        expected.remove((key,q))
    if expected:
        raise ValueError("10e 缺少切割键候选")
    for r in evidence:
        key = r["genomic_bond"]
        if r["candidates"] != joined(possible[key]) or r["assignment"] != assignments[key]:
            raise ValueError(f"10e 记录的候选归属冲突 {key}")
    unshared = {(q,g) for (q,t,p),(g,key,tier) in anchors.items()
                if tier=="T1" and assignments[key]=="UNIQUE_QUERY"}
    return evidence, {r["group"] for r in libs.values()}, possible, unshared


def read_mrna(guides, path=Path("matched_mrna.tsv")):
    if not path.exists() and not path.is_symlink():
        return {}
    valid = {(r["comparison"],r["numerator"],r["denominator"]) for r in guides}
    genes = {r["gene_id"] for r in rows("../09/09a/transcripts.tsv")}
    mrna = {}
    for r in rows(path):
        key = (r["comparison"],r["numerator"],r["denominator"],r["gene_id"])
        if (key in mrna or key[:3] not in valid or key[3] not in genes or not (r["source"] or "").strip()
                or r["matches_design"]!="YES" or r["call"] not in ("UP","DOWN","NS","NA")):
            raise ValueError(f"mRNA 输入重复、方向或基因错误、缺少条件对应依据 {key}")
        mrna[key] = r
    if not mrna:
        raise ValueError("matched_mrna.tsv 已提供但无记录")
    return mrna
