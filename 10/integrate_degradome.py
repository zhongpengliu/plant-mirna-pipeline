"""10e 文库内汇总。键表计数一次，候选表只建立链接，不分摊给 miRNA。"""
from collections import defaultdict, Counter
from pathlib import Path
import gzip
from pare_io import rows, indexed, joined, save, table, libraries, newdir
from score import assignment, official, audit_peaks, site_totals

EVIDENCE = ("library group record_id sequence_id grade gene_id transcript_id position genomic_bond match tools "
            "category raw software_weighted score mfe_ratio p_nominal duplex U tx_weighted W_compatible max_U "
            "unique_peak evidence location assignment candidates coobserved structure umi")
ref = Path("../09/09a")
libs = libraries()
tx = indexed(rows(ref/"transcripts.tsv"),"tool_id")
queries = indexed(rows(ref/"mirnas.tsv"),"tool_id")
guides = indexed(queries.values(),"sequence_id")
sites = defaultdict(list)
possible, gene_set, proven = defaultdict(set),defaultdict(set),defaultdict(set)
contexts = defaultdict(set)
tiers = defaultdict(set)
for r in rows("../09/09c/sites.tsv"):
    sid,t,key = r["sequence_id"],r["transcript_id"],r["genomic_bond"]
    sites[sid,t].append(r)
    if r["anchor"]:
        possible[key].add(sid)
        gene_set[key].add(r["gene_id"])
        tiers[key,sid].add(r["tier"])
        contexts[key,sid].add(t+"@"+r["anchor"])

results = {}
transcripts = set()
for lib,meta in libs.items():
    results[lib] = official(lib,meta["group"],tx,queries,sites)
    for r in results[lib]:
        key,sid = r["genomic_bond"],r["sequence_id"]
        transcripts.add(r["transcript_id"])
        possible[key].add(sid)
        gene_set[key].add(r["gene_id"])
        proven[lib,key].add(sid)
        contexts[key,sid].add(r["transcript_id"]+"@"+str(r["position"]))

out = newdir("10e")
evidence, by_key, summary, candidates = [], [], [], []
with gzip.open(out/"tplot.tsv.gz","wt",compresslevel=4) as plot:
    plot.write("library\ttranscript_id\tposition\traw\tU\tW_compatible\n")
    for lib,meta in libs.items():
        data = results[lib]
        audit_peaks(lib,data,dict(transcripts=transcripts,plot=plot))
        totals = site_totals(lib)
        stats, = rows(Path("10d")/lib/"mapping.tsv")
        if (stats["library"],stats["group"]) != (lib,meta["group"]):
            raise ValueError(f"{lib} 的 10d 文库或分组与 libraries.tsv 不符")
        grouped = defaultdict(list)
        for r in data:
            key = r["genomic_bond"]
            r.update(assignment=assignment(possible[key],guides),candidates=joined(possible[key]),
                     coobserved=joined(proven[lib,key]),structure=meta["structure"],umi=meta["umi"])
            if r["raw"]>totals[key][0] or r["U"]>totals[key][1]:
                raise ValueError(f"转录本计数超出独立键证据 {key}")
            evidence.append(r)
            grouped[key].append(r)
        for key,qs in sorted(possible.items()):
            block = grouped.get(key, [])
            raw,u,w,uncertain = totals[key]
            by_key.append(dict(library=lib,group=meta["group"],genomic_bond=key,genes=joined(gene_set[key]),
                raw_possible=raw,U=u,W_allocated=f"{w:.12g}",unresolved_upstream=uncertain,
                n_candidates=len(qs),candidates=joined(qs),assignment=assignment(qs,guides),
                n_records=len(block),observed_guides=joined(proven[lib,key]),
                evidence=min((x["evidence"] for x in block),default="E0"),
                categories=joined(str(x["category"]) for x in block)))
        counts = Counter(r["evidence"] for r in data)
        if len(grouped) != sum(x["library"]==lib and x["n_records"]>0 for x in by_key):
            raise ValueError("独立键计数与非空记录不一致")
        summary.append(dict(**stats,records=len(data),observed_bonds=len(grouped),E1=counts["E1"],
                            E2=counts["E2"],E3=counts["E3"],no_unique=sum(x["U"]==0 for x in data)))

for key,qs in sorted(possible.items()):
    for q in sorted(qs):
        g = guides[q]
        candidates.append(dict(genomic_bond=key,genes=joined(gene_set[key]),sequence_id=q,grade=g["grade"],
             scope=g["scope"],families=g["families"],prediction=joined(tiers[key,q]) or "PARE_ONLY",
             positions=joined(contexts[key,q]),assignment=assignment(qs,guides),competitors=joined(qs-{q}),
             observed_libraries=joined(lib for lib in libs if q in proven[lib,key])))
table(out/"summary.tsv",summary)
save(out/"degradome_evidence.tsv",EVIDENCE,sorted(evidence,key=lambda r:(r["library"],r["genomic_bond"],
     r["sequence_id"],r["transcript_id"],r["position"])))
save(out/"cleavage_sites.tsv","library group genomic_bond genes raw_possible U W_allocated unresolved_upstream n_candidates candidates assignment n_records observed_guides evidence categories",by_key)
save(out/"cleavage_candidates.tsv","genomic_bond genes sequence_id grade scope families prediction positions assignment competitors observed_libraries",candidates)
print("软件记录",len(evidence),"有记录的独立切割键",len({r["genomic_bond"] for r in evidence}),
      "关系分层",Counter((r["match"],r["evidence"]) for r in evidence))
