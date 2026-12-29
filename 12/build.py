"""12b 离线 HTML。读取 12a 与已完成的上游表，不重跑统计。"""
from pathlib import Path
from collections import Counter
import base64
import csv
import gzip
import json
import sys
sys.path.insert(0,"../09")
from tables import rows, indexed

out = Path("report.html")
if out.exists():
    raise FileExistsError("report.html 已存在，未覆盖")


def load(name,fields=""):
    data=list(rows(name+".tsv"))
    if fields:
        return [{k:x[k] for k in fields.split()} for x in data]
    return data


d = dict(project={"title":"植物 miRNA","subtitle":"成熟序列、切割位点与靶基因的证据汇总"},
         libs=load("../10/10e/summary"),obs=load("12a/observed_sites"),
         ev=load("12a/degradome_evidence"),primary=load("12a/primary_pairs"),
         pri=load("12a/validation_priority","priority comparison call sequence_id grade families gene_id tier symbol depth_check shrunk_log2FC padj evidence assignment candidates library raw U position transcript_id genomic_bond stable target_expression all_scales evaluated_groups"),
         net=load("12a/regulatory_network"),ora=load("12a/enrichment_results"),
         drivers=load("12a/term_drivers"),coverage=load("../11/11b/summary"),de=load("../08/08c/summary"),
         sample=load("../07/07c/summary"),guide=load("../09/09a/mirnas"),
         layers=load("../09/09d/summary"),tools=load("../09/09c/guides"),
         probs=load("../11/11c/summary"),profiles={},images={})
selected_tx = {z["transcript_id"] for z in d["ev"]}
d["txlen"]={x["transcript_id"]:int(x["length"]) for x in rows("../09/09a/transcripts.tsv")
            if x["transcript_id"] in selected_tx}
if d["txlen"].keys() != selected_tx:
    raise ValueError("峰图转录本未在 09a 中找到")
release = Path("../01-02/release.tsv")
d["qc"] = []
if release.exists() or release.is_symlink():
    d["qc"] = load("../01-02/release","sample group raw clean yield_pct status")
    all_qc = indexed(d["qc"],"sample")
    approved = {s:(r["group"],r["clean"]) for s,r in all_qc.items() if r["status"]=="PASS"}
    quantified = indexed(d["sample"],"sample")
    if (not approved or any(r["status"] not in ("PASS","FAIL") for r in d["qc"])
            or approved != {s:(r["group"],r["clean"]) for s,r in quantified.items()}):
        raise ValueError("01–02 放行样本、分组或清洗读数与 07 不符")
d["catalog"] = dict(Counter(r["sequence_grade"] for r in rows("12a/miRNA_catalog.tsv")))
d["sources"] = dict(Counter(r["duplex_tools"] for r in rows("../06/06c/duplex.tsv")))
spectrum = Counter()
for x in rows("12a/miRNA_catalog.tsv"):
    if x["sequence_grade"] in ("S1","S2"):
        spectrum[int(x["length"])]+=int(x["clean_total"])
d["seq_lengths"] = sorted(spectrum.items())
for m in d["libs"]:
    m["lengths"]=load("../10/10d/"+m["library"]+"/lengths")
    if (any(x["library"]!=m["library"] for x in m["lengths"])
            or any(sum(int(x[k]) for x in m["lengths"]) != int(m[k]) for k in ("mapped","retained"))):
        raise ValueError(f"10d 逐长度统计与 10e 不符 {m['library']}")
# 转录本原始峰及其唯一支持峰供交互检查。基因组键读数另表，不在这里累加。
peaks = {(r["transcript_id"],r["library"],r["position"],r["raw"],r["U"]) for r in d["ev"]}
with gzip.open("../10/10e/tplot.tsv.gz","rt") as f:
    for x in csv.DictReader(f,delimiter="\t"):
        peaks.discard((x["transcript_id"],x["library"],x["position"],x["raw"],x["U"]))
        d["profiles"].setdefault(x["transcript_id"],{}).setdefault(x["library"],[]).append(
             [int(x["position"]),int(x["raw"]),int(x["U"]),round(float(x["W_compatible"]),4)])
if peaks:
    raise ValueError("峰图未覆盖 10e 全部记录的文库、切点、raw 和 U")
d["site_observations"]=[r for r in rows("12a/cleavage_sites.tsv") if int(r["n_records"])]
for fig in ("pca","correlation","S1_volcano","S1_priority"):
    f = Path(f"../08/08e/{fig}.png")
    if f.is_file():
        d["images"][fig]="data:image/png;base64,"+base64.b64encode(f.read_bytes()).decode()
payload=json.dumps(d,ensure_ascii=False,separators=(",",":"),allow_nan=False).replace("<",r"\u003c")
page=Path("report.in.html").read_text().replace("__STYLE__",Path("report.css").read_text())
page=page.replace("__SCRIPT__",Path("report.js").read_text()).replace("__DATA__",payload)
with out.open("x",encoding="utf-8") as f:
    f.write(page)
print(out, out.stat().st_size, "bytes")
