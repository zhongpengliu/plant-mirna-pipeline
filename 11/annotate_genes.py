"""11a 按基因映射已核对的功能条目。所有预测基因均保留，显式报告无注释。"""
from collections import defaultdict
from pathlib import Path
import sys
sys.path.insert(0,"../09")
from tables import rows, indexed, save, joined

out = Path("11a")
if out.exists():
    raise FileExistsError(out)
transcripts = indexed(rows("../09/09a/transcripts.tsv"),"transcript_id")
reference = {x["gene_id"] for x in transcripts.values()}
targets = {x["gene_id"] for x in rows("../09/09c/pairs.tsv")}
labels = indexed(rows("source/genes.tsv"),"gene_id")
if not targets <= reference or not labels.keys() <= reference:
    raise ValueError("功能基因 ID 与 09 不一致")
for gene, label in labels.items():
    t = label["transcript_id"]
    if t and (t not in transcripts or transcripts[t]["gene_id"] != gene):
        raise ValueError(f"功能注释的代表转录本与 09a 基因不符 {gene} {t}")
families = ("GO_BP","GO_MF","GO_CC","KEGG")
names = {}
by_gene = defaultdict(lambda: defaultdict(set))
for x in rows("source/terms.tsv"):
    gene,family,term = x["gene_id"],x["family"],x["term_id"]
    if gene not in labels or not term or family not in families:
        raise ValueError(f"功能映射有误 {gene} {family} {term}")
    if names.setdefault((family,term), x["term_name"]) != x["term_name"]:
        raise ValueError(f"同一功能编号名称不一致 {term}")
    by_gene[gene][family].add(term)
data = []
for gene in sorted(targets):
    label = labels.get(gene,{})
    state = "NO_REFERENCE" if gene not in labels else ("MAPPED" if by_gene[gene] else "NO_TERM")
    data.append(dict(gene_id=gene,status=state,**{k:label.get(k,"") for k in ("transcript_id","symbol","KO","PFAM")},
                     **{k:joined(by_gene[gene][k]) for k in families}))
out.mkdir()
save(out/"target_annotation.tsv","gene_id status transcript_id symbol KO PFAM GO_BP GO_MF GO_CC KEGG",data)
save(out/"terms.tsv","family term_id gene_id term_name",
     (dict(family=k,term_id=t,gene_id=g,term_name=names[k,t]) for g in sorted(targets)
      for k in families for t in sorted(by_gene[g][k])))
save(out/"coverage.tsv","family genes_all genes_annotated",
     (dict(family=k,genes_all=len(data),genes_annotated=sum(bool(r[k]) for r in data)) for k in families))
print("预测基因", len(data), "有条目", sum(r["status"]=="MAPPED" for r in data))
