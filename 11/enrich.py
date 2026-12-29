"""11b 先逐比较关联降解证据，富集按去重基因计算。鉴定和历史名单均不受本步影响。"""
from collections import defaultdict
from associate import rows, save, indexed, joined, associate, Path, checked_comparisons, ASSOCIATIONS
from checks import check_design, checked_cleavage
from ora import panels, test_set

out = Path("11b")
if out.exists():
    raise FileExistsError(out)
catalog = indexed(rows("../09/09a/mirnas.tsv"),"sequence_id")
guides = list(rows("../09/09d/guides_by_contrast.tsv"))
groups = check_design(catalog, guides)
evidence, covered_groups, _, unshared = checked_cleavage(catalog, groups)
data = list(associate(evidence, covered_groups, unshared))
comparisons = checked_comparisons(data, guides)
annotation = indexed(rows("11a/target_annotation.tsv"),"gene_id")
if annotation.keys() != {r["gene_id"] for r in data}:
    raise ValueError("11a 未覆盖本批预测靶基因")
fam = ["GO_BP","GO_MF","GO_CC","KEGG"]
terms = {k:defaultdict(set) for k in fam}
names = defaultdict(dict)
assigned = defaultdict(set)
covered = defaultdict(set)
for r in rows("11a/terms.tsv"):
    f,t,g = r["family"],r["term_id"],r["gene_id"]
    if g not in annotation or t in assigned[g,f]:
        raise ValueError(f"11a 功能映射重复或基因不存在 {g} {f} {t}")
    assigned[g,f].add(t)
    terms[f][t].add(g)
    covered[f].add(g)
    names[f][t] = r["term_name"]
for gene, row in annotation.items():
    for family in fam:
        if row[family] != joined(assigned.get((gene,family),())):
            raise ValueError(f"11a 功能映射与注释不符 {gene} {family}")
out.mkdir()
save(out/"associations.tsv",ASSOCIATIONS,data)

results, summary, sets = [],[],[]
for comp in comparisons:
    block = [x for x in data if x["comparison"]==comp]
    for panel,base,selected,top in panels(block):
        bg = {r["gene_id"] for r in base}
        up = {r["gene_id"] for r in selected if r["call"]=="UP"}
        down = {r["gene_id"] for r in selected if r["call"]=="DOWN"}
        for direction,front in [("ALL",up|down),("UP",up),("DOWN",down)]:
            if not front<=bg:
                raise ValueError("前景超出预先限定的可检验背景")
            for f in fam:
                meta = dict(comparison=comp,panel=panel,direction=direction,family=f,removed_guide=top)
                B,F = bg & covered[f],front & covered[f]
                records = test_set(B,terms[f],F,names[f])
                status = ("EMPTY_BACKGROUND" if not B else "EMPTY_FOREGROUND" if not F else "SATURATED" if B==F
                          else "NO_ELIGIBLE_TERMS" if not records else "TESTED")
                summary.append(dict(**meta,background=len(bg),foreground=len(front),N=len(B),n=len(F),
                         missing_background=len(bg-B),missing_foreground=len(front-F),mixed=len(up&down&B),
                         status=status,tests=len(records),significant=sum(r["padj"]<.05 for r in records)))
                sets.append(dict(**meta,background=joined(B),foreground=joined(F),dropped=joined(front-F),
                                 mixed_direction=joined(up&down&B)))
                results.extend(dict(**meta,**r) for r in records)
for name,group in [("summary",summary),("sets",sets)]:
    save(out/f"{name}.tsv"," ".join(group[0]),group)
cols = "comparison panel direction family removed_guide term_id term_name N n K k fold genes p padj"
save(out/"enrichment_results.tsv",cols,results)
save(out/"significant.tsv",cols,(r for r in results if r["padj"]<0.05))
print("正式分析", [x for x in summary if x["panel"]=="MAIN" and x["direction"]=="ALL"])
print("含空集的检验组数",len(summary),"总条目",len(results))
