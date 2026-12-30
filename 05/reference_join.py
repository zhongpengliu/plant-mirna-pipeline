"""05a 只在 --reference 时读本物种参考。检验 03b、04 两张关系表和实测面板的对应。"""
from collections import defaultdict
from pathlib import Path

from records import DISCOVERY, pair, table
from reference import COUNTS, META, MODELS, OUTCOMES
from reference_scope import RECORDS, SCOPE, assay_reason, reference_settings
from reference_models import load_species


def read_checked(path, fields):
    with path.open() as f:
        if f.readline().rstrip("\n").split("\t") != fields:
            raise ValueError(("参考表头异常",path))
    for r in table(path):
        if None in r or None in r.values():
            raise ValueError(("参考列数错误",path))
        yield r


def add_reference(groups, genome, verify, samples):
    db = Path("../03b")
    folder = DISCOVERY/"reference"
    scope,limits = reference_settings(Path(".."))
    data = load_species(db/"miRNA",scope)
    for filename,fields,rows in (("scope.tsv",SCOPE,data.scope_rows),
                                 ("scope_records.tsv",RECORDS,data.records)):
        actual = [tuple(r.values()) for r in read_checked(folder/filename,fields.split())]
        if actual != [tuple(map(str,r)) for r in rows]:
            raise ValueError(("04 参考范围、来源或排除记录与输入不符",filename))
    annotated, taxa, labels, parents = (defaultdict(set) for _ in range(4))
    expected = {}
    for r in data.entries:
        name,dbid,acc,seq = r["taxon"],r["source"],r["accession"],r["sequence"]
        reason = assay_reason(seq, limits)
        if not reason:
            annotated[seq,r["role"]].add(dbid+"/"+acc)
            taxa[seq].add(name)
            labels[seq].add(dbid+"/"+r["label"])
            parents[seq].update(dbid+"/"+p for p in r["precursor_accessions"].split(",") if p)
        if r["role"]=="mature":
            # 04 在可测范围检查之后才展开亲本。提前退出只能有一条无亲本、无模型的去向。
            for parent in ([""] if reason else r["precursor_accessions"].split(",")):
                expected[name,dbid,acc,parent] = seq,reason,r["label"]
    models, associations = {}, defaultdict(set)
    for r in read_checked(folder/"models.tsv",MODELS.split()):
        key = r["model_id"]
        parent = data.parents.get((r["taxon"],r["source"],r["parent"]))
        if not key or key in models or not parent or parent["sequence"]!=r["pre_seq"]:
            raise ValueError(("参考模型编号或亲本异常",key))
        p = pair(r)
        if p.p5.seq!=r["5p_seq"] or p.p3.seq!=r["3p_seq"]:
            raise ValueError(("参考双臂顺序错误",key))
        pre = (p.chrom,p.strand,int(r["pre_start"]),int(r["pre_end"]),r["pre_seq"])
        verify(p,pre,genome)
        models[key] = r
        for a in (p.p5,p.p3):
            associations[a.seq].add(key)
            taxa[a.seq].add(r["taxon"])
        # tool、library、primary_arm 均留空。数据库不增加预测工具票数。
        groups[p].append(("","",key,"",*pre[2:],r["basis"]))
    seen, linked, events = set(),set(),set()
    outcomes = defaultdict(set)
    for r in read_checked(folder/"outcomes.tsv",OUTCOMES.split()):
        idx = r["taxon"],r["source"],r["accession"],r["parent"]
        event = idx+(r["outcome"],r["model_id"])
        if (event in events or not r["outcome"] or idx not in expected
                or expected[idx][0]!=r["sequence"] or expected[idx][2]!=r["label"]):
            raise ValueError(("参考序列或亲本不一致",idx))
        reason = expected[idx][1]
        if reason or r["outcome"] in ("ambiguous_sequence","outside_assay"):
            if r["outcome"]!=reason or r["model_id"]:
                raise ValueError(("提前退出的原因或模型编号错误",idx))
        if bool(r["model_id"]) != (r["outcome"] in ("annotated_star","paired_mature","inferred_partner")):
            raise ValueError(("建模结果与模型编号冲突",idx))
        events.add(event)
        outcomes[r["sequence"]].add(r["outcome"])
        seen.add(idx)
        if r["model_id"]:
            key = r["model_id"]
            m = models.get(key)
            if (not m or m["taxon"]!=idx[0] or m["source"]!=idx[1] or m["parent"]!=idx[3]
                    or r["outcome"]!=m["basis"]
                    or key not in associations[r["sequence"]]):
                raise ValueError(("参考模型关联错误",idx,key))
            linked.add(key)
    if seen!=expected.keys() or linked!=models.keys():
        raise ValueError("参考记录缺少去向或模型无来源")
    header = (META+" "+COUNTS).split()+samples
    panel = {}
    for r in read_checked(folder/"panel.tsv",header):
        seq = r["sequence"]
        if not seq or seq in panel or seq not in taxa or r["taxon"]!=",".join(sorted(taxa[seq])):
            raise ValueError(("参考重复或物种不符",seq))
        for col,vals in (("mature_accessions",annotated.get((seq,"mature"),set())),
                         ("star_accessions",annotated.get((seq,"star"),set())),
                         ("reference_labels",labels[seq]), ("reference_parents",parents[seq]),
                         ("reference_outcomes",outcomes.get(seq,set())),
                         ("reference_models",associations.get(seq,set()))):
            if r[col]!=",".join(sorted(vals)):
                raise ValueError(("参考编号或模型不一致",seq,col))
        for role in ("mature","star"):
            sources = {a.split("/",1)[0] for a in annotated.get((seq,role),set())}
            if r[role+"_sources"]!=",".join(sorted(sources)):
                raise ValueError(("参考角色与来源不一致",seq,role))
        obs = [int(r[s]) for s in samples]
        if min(obs)<0 or sum(obs)!=int(r["clean_total"]) or sum(n>0 for n in obs)!=int(r["detected_libraries"]):
            raise ValueError(("参考计数异常",seq))
        panel[seq]=r
    if panel.keys()!=({s for s,role in annotated}|associations.keys()):
        raise ValueError("参考成熟体、星链或配对序列清单不完整")
    print("参考范围",scope.taxon,scope.subspecies,scope.sources,"模型",len(models),"面板",len(panel))
    return folder/"panel.tsv"
