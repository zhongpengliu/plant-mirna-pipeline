"""11c 排序与网络导出。一个切割键单独成节点，标签数只见 10e，网络边不携带 read 权重。"""
from collections import defaultdict, Counter
from associate import rows, indexed, save, joined, rank, Path, checked_comparisons, ASSOCIATIONS
from checks import check_design, checked_cleavage, read_mrna

out = Path("11c")
if out.exists():
    raise FileExistsError(out)
catalog = indexed(rows("../09/09a/mirnas.tsv"),"sequence_id")
annotation = indexed(rows("11a/target_annotation.tsv"),"gene_id")
records = list(rows("11b/associations.tsv"))
guides = list(rows("../09/09d/guides_by_contrast.tsv"))
groups = check_design(catalog, guides)
comparisons = checked_comparisons(records, guides)
evidence, covered_groups, possible, _ = checked_cleavage(catalog, groups)
source = {(r["library"],r["record_id"]):r for r in evidence}
mrna = read_mrna(guides)

priority = []
by_pair = {}
for x in records:
    if x["evaluated_groups"] != joined({x["numerator"],x["denominator"]} & covered_groups):
        raise ValueError(f"11b 与 10e 的降解文库覆盖不符 {x['comparison']}")
    if x["library"] or x["record_id"] or x["evidence"] not in ("E0","NA"):
        record = source.get((x["library"],x["record_id"]))
        if (not record or record["group"] not in (x["numerator"],x["denominator"])
                or any(x[k] != record[k] for k in record.keys() & x.keys())):
            raise ValueError(f"11b 代表记录与 10e 不符 {x['library']} {x['record_id']}")
    if x["role"]=="CATALOG":
        continue
    comp,s,g = x["comparison"],x["sequence_id"],x["gene_id"]
    a = annotation[g]
    m = mrna.get((comp,x["numerator"],x["denominator"],g),{})
    call = m.get("call","NA")
    direction = ("INVERSE" if call in ("UP","DOWN") and call!=x["call"] else "SAME" if call==x["call"]
                 else "NS" if call=="NS" else "NOT_ASSESSED")
    item = dict(priority=rank(x),**x,sequence=catalog[s]["sequence"],families=catalog[s]["families"],
                symbol=a["symbol"],KO=a["KO"],PFAM=a["PFAM"],annotation=a["status"],
                target_expression=direction,mrna_call=call,mrna_source=m.get("source",""))
    if (comp,s,g) in by_pair:
        raise ValueError("同一比较重复计入关系")
    by_pair[comp,s,g] = item
    priority.append(item)
priority.sort(key=lambda x: tuple(x[k] for k in ("priority","comparison","sequence_id","gene_id")))
cols = ("priority "+ASSOCIATIONS+" sequence families symbol KO PFAM annotation target_expression mrna_call mrna_source")
out.mkdir()
save(out/"validation_priority.tsv",cols,priority)
save(out/"S1_primary.tsv",cols,(x for x in priority if x["role"]=="S1_PRIMARY"))
save(out/"S2_supplement.tsv",cols,(x for x in priority if x["role"]=="S2_SUPPLEMENT"))

# 仅以本比较内同一条 T1/T2 记录连接切割键，其余预测在 priority 表。
grouped = defaultdict(list)
by_gene = defaultdict(set)
for r in evidence:
    if r["evidence"] not in ("E1","E2"):
        continue
    for comp in comparisons:
        s,g = r["sequence_id"],r["gene_id"]
        x = by_pair.get((comp,s,g))
        if not x or r["group"] not in (x["numerator"],x["denominator"]) or r["match"]!=x["tier"]:
            continue
        grouped[comp,g,r["genomic_bond"]].append(r)
        by_gene[comp,g].add(x["call"])

net,edges,nodes = [],[],{}
for (comp,g,key),group in sorted(grouped.items()):
    ids = sorted({r["sequence_id"] for r in group})
    pairs = [by_pair[comp,s,g] for s in ids]
    net.append(dict(comparison=comp,gene_id=g,genomic_bond=key,symbol=annotation[g]["symbol"],
        candidates=joined(possible[key]),supported_DE_guides=joined(ids),
        DE_directions=joined(x["sequence_id"]+"="+x["call"] for x in pairs),
        candidate_grades=joined(s+"="+catalog[s]["grade"] for s in possible[key]),
        assignment=group[0]["assignment"],libraries=joined(x["library"] for x in group),
        guide_evidence=joined(x["sequence_id"]+"="+x["library"]+":"+x["evidence"] for x in group),
        mixed_direction=int(len(by_gene[comp,g])>1)))
    nodes["gene:"+g] = ("gene",g)
    nodes["site:"+key] = ("site",key)
    edges.append((comp,"site:"+key,"gene:"+g,"located_in"))
    for s in sorted(possible[key]):
        nodes["guide:"+s] = ("miRNA",s)
        edges.append((comp,"guide:"+s,"site:"+key,
                      "DE_with_site_support" if s in ids else "possible_competitor"))
save(out/"regulatory_network.tsv","comparison gene_id genomic_bond symbol candidates supported_DE_guides DE_directions candidate_grades assignment libraries guide_evidence mixed_direction",net)
save(out/"nodes.tsv","id type label",(dict(id=i,type=t,label=l) for i,(t,l) in sorted(nodes.items())))
save(out/"edges.tsv","comparison source target relation",
     (dict(comparison=c,source=s,target=t,relation=m) for c,s,t,m in sorted(set(edges))))
summary = []
for comp in comparisons:
    for p in ("P1","P2","P3","P4"):
        block = [x for x in priority if x["comparison"]==comp and x["priority"]==p]
        summary.append(dict(comparison=comp,priority=p,pairs=len(block),
             guides=len({x["sequence_id"] for x in block}),genes=len({x["gene_id"] for x in block}),
             sensitive=sum(x["depth_check"]=="SENSITIVE" for x in block),
             shared=sum(x["assignment"].startswith("SHARED") for x in block)))
save(out/"summary.tsv","comparison priority pairs guides genes sensitive shared",summary)
print("差异关系行",Counter(x["priority"] for x in priority),"按比较和基因去重的键",len(net))
