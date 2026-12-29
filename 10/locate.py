"""10d 独立核对 Bowtie。全转录本搜索决定唯一性，随后只为目标转录本保留峰图。"""
from collections import defaultdict, Counter
from pathlib import Path
from itertools import groupby
from bisect import bisect_left
import csv
import gzip
import math
import sys
from pare_io import libraries, rows, indexed, table, newdir, joined, fasta, genomic, check_library


def prepare_tx(x):
    # 正负链外显子已按转录方向排列。保留每段末端及计算基因组位置所需的偏移。
    ends, offsets = [], []
    k = 0
    sign = 1 if x["strand"] == "+" else -1
    for exon in x["exons"].split(","):
        a,b = map(int,exon.split("-"))
        offsets.append((a if sign == 1 else b) - sign*(k+1))
        k += b-a+1
        ends.append(k)
    if k != int(x["length"]) or x["strand"] not in {"+","-"}:
        raise ValueError(x["transcript_id"])
    return (x["chrom"]+":"+x["strand"], sign, ends, offsets, x["gene_id"])


def position(tx, p):
    base, sign, ends, offsets, gene = tx
    j = bisect_left(ends,p)
    right = offsets[j]+p*sign
    left = offsets[bisect_left(ends,p-1)]+(p-1)*sign if p>1 else None
    return (base, right), (left, gene)


def classify(sites):
    # sites[5′端] = 所有可能的(上游碱基,基因)。同键异构体只保留一个解释。
    if len(sites)==1:
        contexts = next(iter(sites.values()))
        if len(contexts)==1 and next(iter(contexts))[0] is not None:
            return "unique"
    genes = {gene for ctx in sites.values() for _,gene in ctx}
    if len(genes)>1:
        return "multi_gene"
    return "multi_end" if len(sites)>1 else "uncertain_bond"


def observed_forms(tags,stats=None):
    # 10b 已以 C 排序规则按标签名聚集。严禁将同一条标签拆成多组。
    previous = ""
    for name, block in groupby(tags, lambda line:line.split("\t",1)[0]):
        if name <= previous:
            raise ValueError("比对文件未按标签名排序")
        previous = name
        n = int(name.rsplit("_x",1)[1])
        records = set()
        seq = None
        nrows = 0
        for line in block:
            nrows += 1
            parts = line.rstrip("\n").split("\t")
            if len(parts)!=8 or parts[1]!="+" or parts[7] or (seq and seq!=parts[4]):
                raise ValueError(f"异常 Bowtie 行 {name}")
            seq = parts[4]
            records.add((parts[2],int(parts[3])+1))
        if n < 1 or len(records) != nrows:
            raise ValueError(f"标签位置不完整或异常 {name}")
        # 第七列不能代替实际定位数。每一条命中都与完整的官方 align 双向核对。
        if stats is not None and len(records) != int(parts[6])+1:
            stats["field7_disagree_types"] += 1
        yield name, seq, n, records


def all_targets(tx):
    targets = set()
    for x in rows("../09/09c/sites.tsv"):
        if x["anchor"]:
            targets.add((x["transcript_id"],int(x["anchor"])))
    # 为同一批转录本保留各库峰图，包括只有 PAREsnip2 命中的靶标。
    for name in libraries():
        folder = Path("10c") / name
        meta, = rows(folder/"summary.tsv")
        result, = (folder/"official").glob("*.csv")
        with result.open(encoding="utf-8-sig",newline="") as f:
            records = list(csv.DictReader(f,strict=True))
        if meta["library"] != name or len(records)!=int(meta["records"]):
            raise ValueError(f"10c 未完整输出 {name}")
        for x in records:
            t = x["Gene ID"].strip().lstrip(">").split()[0]
            targets.add((tx[t]["transcript_id"],int(x["Cleavage Position"])))
    return targets


def official_map(lib, ref):
    # 先验序列与终点。给定精确比对的起点和读长就确定了序列，避免在内存里重复存储。
    mapped = defaultdict(dict)
    path, = (Path("10c")/lib/"official").glob("*.align")
    with path.open() as f:
        for line in f:
            t,label,first,last,strand,errors = line.rstrip().split("\t")
            seq,count = label.rsplit(" (",1)
            p,end = int(first),int(last)
            if strand!="+" or errors!="0" or p<1 or ref[t][p-1:end]!=seq or (p,len(seq)) in mapped[t]:
                raise ValueError(f"官方比对异常 {t} {p}")
            mapped[t][p,len(seq)] = int(count.rstrip(")"))
    return mapped


def main(lib):
    src = Path("10b")/lib
    summary, = rows(src/"summary.tsv")
    check_library(summary, libraries()[lib])
    tx = indexed(rows("../09/09a/transcripts.tsv"),"tool_id")
    ref = dict(fasta("../09/09a/transcripts.fa"))
    if ref.keys()!=tx.keys() or any(len(ref[t]) != int(row["length"]) for t,row in tx.items()):
        raise ValueError("参考与转录本表不一致")
    remaining = official_map(lib,ref)
    models = {t:prepare_tx(x) for t,x in tx.items()}
    codes = {x["transcript_id"]:t for t,x in tx.items()}
    targets = all_targets(tx)
    endpoints = {position(models[codes[t]],p)[0] for t,p in targets}
    keep = {codes[t] for t,p in targets}
    out = newdir(Path("10d") / lib)
    peaks = {t:defaultdict(lambda:[0,0,0.0,0.0]) for t in keep}
    totals, by_nt, end_sum = Counter(), defaultdict(Counter), defaultdict(Counter)
    with (src/"hits.bwt").open() as f, gzip.open(out/"tag_hits.tsv.gz","wt") as g:
        writer = csv.writer(g,delimiter="\t",lineterminator="\n")
        writer.writerow("library tag sequence count n_hits n_ends n_genes status endpoint upstream gene_id transcript_id position W_end".split())
        for name,seq,n,hits in observed_forms(f,totals):
            sites = defaultdict(set)
            locations = []
            for t,p in hits:
                if p<1 or ref[t][p-1:p-1+len(seq)]!=seq:
                    raise ValueError(f"参考或坐标不符 {name} {t} {p}")
                if remaining[t].pop((p,len(seq)),None)!=n:
                    raise ValueError(f"两份比对的位置或丰度不一致 {name} {t} {p}")
                e,ctx = position(models[t],p)
                sites[e].add(ctx)
                locations.append((t,p,e,ctx))
            status = classify(sites)
            u = n if status=="unique" else 0
            w = n/len(sites)
            # 同一个起点即使有多个上游或异构体，W 也只进入其起点表一次。
            totals["mapped"] += n
            totals["tag_types"] += 1
            totals["hits"] += len(hits)
            totals[status] += n
            totals["weighted_total"] += w*len(sites)
            if len(hits)>1:
                totals["multiple_tx_hits"] += n
                totals["collapsed_unique"] += u
            by_nt[len(seq)]["mapped"] += n
            by_nt[len(seq)][status] += n
            for e in sites:
                if e in endpoints:
                    r = end_sum[e]
                    r["raw_possible"] += n
                    r["U"] += u
                    r["W"] += w
                    r[status] += n
                    r["n_types"] += 1
            for t,p,e,ctx in locations:
                if t in keep:
                    a = peaks[t][p]
                    a[0] += n
                    a[1] += u
                    a[2] += n/len(hits)
                    a[3] += w   # 该转录本与起点的兼容权重，仅用于作图，禁止跨转录本相加
            if sites.keys() & endpoints:
                genes = {x[3][1] for x in locations}
                for t,p,(base,right),(left,gene) in sorted(locations):
                    writer.writerow([lib,name,seq,n,len(hits),len(sites),len(genes),status,
                                     f"{base}:{right}",left,gene,tx[t]["transcript_id"],p,format(w,".12g")])
    if any(remaining.values()):
        raise ValueError("官方 align 有 Bowtie 未找到的命中")
    lengths = []
    for x in rows(src/"lengths.tsv"):
        a = by_nt[int(x["nt"])]
        lengths.append(dict(**x,mapped=a["mapped"],unique=a["unique"],multi_gene=a["multi_gene"],
                            multi_end=a["multi_end"],uncertain_bond=a["uncertain_bond"]))
    table(out/"lengths.tsv", lengths)
    sites = []
    for (base,right) in sorted(endpoints):
        r = end_sum[base,right]
        sites.append(dict(library=lib,endpoint=f"{base}:{right}",raw_possible=r["raw_possible"],U=r["U"],
                          W=format(r["W"],".12g"),multi_gene=r["multi_gene"],multi_end=r["multi_end"],
                          uncertain_bond=r["uncertain_bond"],tag_types=r["n_types"]))
    if sites:
        table(out/"endpoints.tsv", sites)
    with gzip.open(out/"profiles.tsv.gz","wt",compresslevel=4) as g:
        g.write("transcript_id\tposition\traw\tU\ttx_weighted\tW_compatible\n")
        for t,counts in sorted(peaks.items()):
            for p,(raw,u,old,w) in sorted(counts.items()):
                g.write(f"{tx[t]['transcript_id']}\t{p}\t{raw}\t{u}\t{old:.12g}\t{w:.12g}\n")
    fields = "mapped tag_types hits unique multiple_tx_hits collapsed_unique multi_gene multi_end uncertain_bond weighted_total field7_disagree_types".split()
    if (not 0 < totals["mapped"] <= int(summary["retained"])
        or not math.isclose(totals["weighted_total"],totals["mapped"],abs_tol=1e-5)
        or totals["mapped"]!=sum(totals[s] for s in ("unique","multi_end","multi_gene","uncertain_bond"))):
        raise ValueError("标签总数与分流不符")
    data = dict(**summary,**{k:totals[k] for k in fields})
    table(out/"mapping.tsv",[data])
    print(data)


if __name__ == "__main__":
    main(sys.argv[1])
