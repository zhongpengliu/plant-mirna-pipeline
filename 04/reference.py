"""从本物种的完整 03b 记录生成独立参考候选，不接收论文或人工名单。"""
from collections import Counter, defaultdict
from pathlib import Path

from collect import write
from evidence import query
from readers import Genome, table
from reference_models import load_species, locate_hairpins, partner, project
from reference_scope import RECORDS, SCOPE, assay_reason, reference_settings

REF = Path("../03a/01_genome")
DB = Path("../03b")
PAIR = "chrom strand 5p_start 5p_end 5p_seq 3p_start 3p_end 3p_seq"
MODELS = "model_id source parent basis "+PAIR+" pre_start pre_end pre_seq taxon"
OUTCOMES = "source accession label sequence parent outcome model_id taxon"
META = ("sequence taxon mature_sources mature_accessions star_sources star_accessions "
        "reference_labels reference_parents reference_outcomes reference_models")
COUNTS = "clean_total detected_libraries mature_id star_id genome_loci te_any_loci nc_types"


def join(values):
    return ",".join(sorted(set(values)))


def inputs():
    scope,limits = reference_settings(Path(".."))
    samples = list(table("inputs/samples.tsv"))
    names = {r["sample"]:int(r["clean"]) for r in samples}
    clean = [r for r in table("../03c/counts/samples.tsv")]
    if (not samples or len(names)!=len(samples) or len(names)!=len(clean)
            or names!={r["sample"]:int(r["clean"]) for r in clean}
            or min(names.values())<=0 or not Path("inputs/genome.fa").samefile(REF/"genome.fa")):
        raise ValueError("04 参考、样本或读数与 03a/c 不符")
    return scope,limits,list(names)


def models_for(r, parents, children, positions, limits):
    """一条成熟体可有多个亲本及多个基因组位置，逐一报告。"""
    db,seq = r["source"],r["sequence"]
    reason = assay_reason(seq, limits)
    if reason:
        yield "", reason, None
        return
    if not r["precursor_accessions"]:
        yield "", r["relationship"], None
        return
    for acc in sorted(r["precursor_accessions"].split(",")):
        key = (r["taxon"], db, acc)
        hp = parents[key]
        pos = positions.get(hp["sequence_id"])
        if not pos:
            reason = "ambiguous_precursor" if set(hp["sequence"])-set("ACGT") else "no_exact_precursor"
            yield acc,reason,None
            continue
        arms,basis = partner(r,children[key],hp["sequence"],limits)
        if arms is None:
            yield acc,basis,None
            continue
        for chrom,strand,a,b in sorted(pos):
            x,y = [project(a,b,strand,*arm) for arm in arms]
            yield acc,basis,(db,acc,basis,chrom,strand,*x,*y,a,b,hp["sequence"],r["taxon"])


def build(limits, data, positions):
    proposals, events = set(), []
    meta = defaultdict(lambda: defaultdict(set))
    for r in data.entries:
        db,seq,role = r["source"],r["sequence"],r["role"]
        if not assay_reason(seq, limits):
            tags = meta[seq]
            tags["taxon"].add(r["taxon"])
            tags[role+"_sources"].add(db)
            tags[role+"_accessions"].add(db+"/"+r["accession"])
            tags["reference_labels"].add(db+"/"+r["label"])
            tags["reference_parents"].update(db+"/"+p for p in r["precursor_accessions"].split(",") if p)
        if role!="mature":
            continue
        for acc,reason,model in models_for(r,data.parents,data.children,positions,limits):
            events.append((db,r["accession"],r["label"],seq,acc,reason,model,r["taxon"]))
            if model:
                proposals.add(model)
            if seq in meta:
                meta[seq]["reference_outcomes"].add(reason)
    ids = {p:f"REF{i:06d}" for i,p in enumerate(sorted(proposals),1)}
    for p,key in ids.items():
        for seq in (p[7],p[10]):
            meta[seq]["reference_models"].add(key)
            meta[seq]["taxon"].add(p[-1])
    rows = [[key,*p] for p,key in ids.items()]
    links = [[*e[:-2],ids.get(e[-2],""),e[-1]] for e in events]
    tags = [[seq,*(join(meta[seq][k]) for k in META.split()[1:])] for seq in sorted(meta)]
    return rows,links,tags


def main():
    out = Path("reference")
    if out.exists() or out.is_symlink():
        raise FileExistsError(out)
    scope,limits,names = inputs()
    data = load_species(DB/"miRNA",scope)
    out.mkdir()
    genome = Genome(REF/"genome.fa")
    positions = locate_hairpins(genome,REF/"genome",data.parents,out)
    genome.file.close()
    models,events,meta = build(limits,data,positions)
    write(out/"scope.tsv",SCOPE,data.scope_rows)
    write(out/"scope_records.tsv",RECORDS,data.records)
    write(out/"models.tsv",MODELS,models)
    write(out/"outcomes.tsv",OUTCOMES,events)
    # 独立从 03c 连接计数，不依赖四软件终表。未检出须在 07b 用完整计数表再核实。
    matched = query("../03c/annotation/sources.tsv.gz",names,{r[0] for r in meta}) if meta else {}
    rows = []
    for r in meta:
        ann,obs = matched.get(r[0],(["","","NA","NA",""],dict.fromkeys(names,0)))
        if min(obs.values())<0 or (r[0] in matched and not sum(obs.values())):
            raise ValueError(("03c 计数异常",r[0]))
        rows.append([*r,sum(obs.values()),sum(n>0 for n in obs.values()),*ann,*(obs[s] for s in names)])
    fields = (META+" "+COUNTS).split()+names
    if len(fields)!=len(set(fields)):
        raise ValueError("样本名与参考表保留字段冲突")
    write(out/"panel.tsv",fields,rows)
    print("参考物种",scope.taxon,"明确纳入的亚种",scope.subspecies,"来源",scope.sources,"清洗长度范围",limits,"去重成熟体",sum(bool(r[2]) for r in meta),
          "参考模型",len(models),"成熟体与前体关联去向",Counter(e[5] for e in events))
    print("查看 reference/scope.tsv、scope_records.tsv、outcomes.tsv、models.tsv、panel.tsv。未启动 05。")


if __name__=="__main__":
    main()
