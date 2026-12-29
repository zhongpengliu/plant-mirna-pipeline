"""12a 只汇总正式结果。各级表逐步去重，避免对多转录本、多比较或竞争序列重复计数。"""
from collections import defaultdict, Counter
from pathlib import Path
import sys
import shutil
sys.path.insert(0,"../09")
from tables import rows, joined, save, indexed


def group(block,fields):
    result=defaultdict(list)
    for x in block:
        result[tuple(x[k] for k in fields.split())].append(x)
    return result


def checked_primary(priority, primary, summary):
    """逐比较去重前，验证优先关系行与 11c 汇总、S1 主表一一对应。"""
    counts = Counter()
    ids = set()
    expected = {}
    for row in priority:
        key = row["comparison"],row["sequence_id"],row["gene_id"]
        if key in ids:
            raise ValueError(f"重复优先关系 {key}")
        ids.add(key)
        counts[row["comparison"],row["priority"]] += 1
        if row["priority"] in ("P1","P2","P3"):
            expected[key] = row
    totals = {(r["comparison"],r["priority"]):int(r["pairs"]) for r in summary}
    if not totals or len(totals)!=len(summary) or counts != Counter(totals):
        raise ValueError("11c 优先关系与逐比较汇总不符")
    for row in primary:
        key = row["comparison"],row["sequence_id"],row["gene_id"]
        if expected.pop(key,None) != row:
            raise ValueError(f"11c 主表关系重复或与优先关系不符 {key}")
    if expected:
        raise ValueError("11c 主表缺少优先关系")


def checked_sites(libraries, candidates, data, sites):
    """10e 对每个文库 × 候选切割键都输出一行。先验全表，再汇总有记录的键。"""
    if not libraries:
        raise ValueError("10e 缺少文库汇总")
    possible = defaultdict(set)
    for row in candidates:
        bond, q = row["genomic_bond"], row["sequence_id"]
        if not bond or not q or q in possible[bond]:
            raise ValueError(f"10e 候选键或序列缺失、重复 {bond} {q}")
        possible[bond].add(q)
    records = group(data,"library genomic_bond")
    seen = set()
    observed = defaultdict(list)
    for row in sites:
        lib, bond = row["library"], row["genomic_bond"]
        key = lib, bond
        if (lib not in libraries or bond not in possible or key in seen
                or row["group"] != libraries[lib]["group"]):
            raise ValueError(f"10e 文库、分组或切割键不符或重复 {key}")
        seen.add(key)
        block = records.pop(key, [])
        if (int(row["n_candidates"]) != len(possible[bond]) or row["candidates"] != joined(possible[bond])
                or int(row["n_records"]) != len(block)
                or any(r["evidence"] not in ("E1","E2","E3") or r["group"] != row["group"]
                       or r["sequence_id"] not in possible[bond] for r in block)
                or row["evidence"] != min((r["evidence"] for r in block), default="E0")):
            raise ValueError(f"10e 逐库切割键的候选、记录数或证据等级不符 {key}")
        # E0 仅表示无软件记录，允许该键有降解标签。
        if block:
            observed[bond].append(row)
    if records or len(seen) != len(libraries) * len(possible):
        raise ValueError("10e 未覆盖全部文库与候选切割键，含零记录 E0")
    return observed


def main():
    out=Path("12a")
    if out.exists():
        raise FileExistsError(out)
    primary=list(rows("../11/11c/S1_primary.tsv"))
    checked_primary(rows("../11/11c/validation_priority.tsv"),primary,list(rows("../11/11c/summary.tsv")))
    libraries = indexed(rows("../10/10e/summary.tsv"),"library")
    data = list(rows("../10/10e/degradome_evidence.tsv"))
    keys = checked_sites(libraries, rows("../10/10e/cleavage_candidates.tsv"), data,
                         rows("../10/10e/cleavage_sites.tsv"))
    for lib, summary in libraries.items():
        block = [x for x in data if x["library"] == lib]
        if (len(block) != int(summary["records"])
                or len({r["genomic_bond"] for r in block}) != int(summary["observed_bonds"])):
            raise ValueError(f"{lib} 软件记录数或检出键数不等")
    out.mkdir()
    transfer = {"miRNA_catalog":"07/07a/mirna_sequences","miRNA_counts":"07/07b/counts","miRNA_DE":"08/08c/all",
        "target_predictions":"09/09c/pairs","target_annotation":"11/11a/target_annotation",
        "cleavage_sites":"10/10e/cleavage_sites","cleavage_candidates":"10/10e/cleavage_candidates",
        "degradome_evidence":"10/10e/degradome_evidence","enrichment_results":"11/11b/enrichment_results",
        "regulatory_network":"11/11c/regulatory_network","validation_priority":"11/11c/validation_priority"}
    for target,source in transfer.items():
        shutil.copyfile("../"+source+".tsv",out/(target+".tsv"))
    by_pair=group(primary,"sequence_id gene_id")
    items=[]
    # 同级时优先有可用文库的比较。NA 无适用文库，E0 已评估但无对应证据。
    evidence_order = {"E1": 1, "E2": 2, "E3": 3, "E0": 4, "NA": 5}
    for (s,g),records in sorted(by_pair.items()):
        b=min(records,key=lambda r:(r["priority"],evidence_order[r["evidence"]],r["comparison"]))
        items.append(dict(sequence_id=s,gene_id=g,symbol=b["symbol"],families=b["families"],
            best_priority=b["priority"],comparisons=joined(r["comparison"]+"="+r["priority"] for r in records),
            best_comparison=b["comparison"],call=b["call"],evidence=b["evidence"],assignment=b["assignment"],
            supported_bonds=joined(r["supported_bonds"] for r in records if r["supported_bonds"]),
            sensitive_in=joined(r["comparison"] for r in records if r["depth_check"]=="SENSITIVE")))
    save(out/"primary_pairs.tsv","sequence_id gene_id symbol families best_priority comparisons best_comparison call evidence assignment supported_bonds sensitive_in",items)

    sites = []
    for key,block in sorted(keys.items()):
        sites.append(dict(genomic_bond=key,genes=block[0]["genes"],candidates=block[0]["candidates"],
             assignment=block[0]["assignment"],best_evidence=min(r["evidence"] for r in block),
             libraries=joined(x["library"] for x in block),U_by_library=joined(x["library"]+"="+x["U"] for x in block),
             records=sum(int(x["n_records"]) for x in block)))
    save(out/"observed_sites.tsv","genomic_bond genes candidates assignment best_evidence libraries U_by_library records",sites)
    if sum(s["records"] for s in sites)!=len(data):
        raise ValueError("独立键回查未覆盖全部软件行")
    print("正式关系",Counter(r["best_priority"] for r in items),"独立键",Counter(r["best_evidence"] for r in sites))

    # 每个主分析显著条目的实际贡献序列和各敏感性集合的 q。未进入该集合检验的项保留空白。
    terms=list(rows(out/"enrichment_results.tsv"))
    lookup={(r["comparison"],r["direction"],r["family"],r["term_id"],r["panel"]):r for r in terms}
    audit=[]
    for r in terms:
        if r["panel"]!="MAIN" or float(r["padj"])>=.05:
            continue
        comp,direction,term = r["comparison"],r["direction"],r["term_id"]
        genes=set(r["genes"].split(";"))
        links=[x for x in primary if x["comparison"]==comp and x["gene_id"] in genes
               and direction in ("ALL",x["call"])]
        index=group(links,"sequence_id")
        sizes={s:len({x["gene_id"] for x in hits}) for (s,),hits in index.items()}
        if {x["gene_id"] for x in links}!=genes:
            raise ValueError("功能命中基因和 miRNA 关系不一致")
        audit.append(dict(**r,n_guides=len(sizes),guide_degrees=joined(f"{q}={k}" for q,k in sizes.items()),
           n_cut=len({x["gene_id"] for x in links if x["evidence"] in ("E1","E2")}),
           n_stable=len({x["gene_id"] for x in links if x["depth_check"]=="KEPT"}),
           **{p+"_q":lookup.get((comp,direction,r["family"],term,p),{}).get("padj","") for p in ("CLEAN_ROBUST","UNSHARED","CLEAVAGE","S1_S2")}))
    save(out/"term_drivers.tsv","comparison panel direction family removed_guide term_id term_name N n K k fold genes p padj n_guides guide_degrees n_cut n_stable CLEAN_ROBUST_q UNSHARED_q CLEAVAGE_q S1_S2_q",audit)
    print("主分析显著条目（按比较、方向计）",len(audit),"单一序列贡献",sum(z["n_guides"]==1 for z in audit))


if __name__=="__main__":
    main()
