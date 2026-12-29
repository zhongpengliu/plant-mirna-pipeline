"""10e 逐条核对官方 CSV。精确匹配用成熟序列、原转录本和切割点三者，互不借用证据。"""
from collections import defaultdict
import csv
import gzip
from pathlib import Path
import re
from pare_io import rows, indexed, bond, joined


def checked_sites(tx, guides):
    """将 09c 的查询、基因和切割键回查到本次 09a，保留无锚点的候选。"""
    lookup = indexed(tx.values(), "transcript_id")
    counts = defaultdict(int)
    for row in rows("../09/09c/sites.tsv"):
        q, t, g = row["sequence_id"], row["transcript_id"], row["gene_id"]
        p = row["anchor"]
        if (q not in guides or guides[q]["grade"] != row["grade"]
                or t not in lookup or lookup[t]["gene_id"] != g):
            raise ValueError(f"09c 位点与 09a 查询或转录本不符 {q} {t} {g}")
        if bool(p) != (row["tier"] in ("T1","T2")) or (p and bond(lookup[t],int(p)) != row["genomic_bond"]):
            raise ValueError(f"09c 切割键与 09a 参考不符 {q} {t} {p}")
        counts[q,g] += 1
        yield row
    for pair in rows("../09/09c/pairs.tsv"):
        key = pair["sequence_id"], pair["gene_id"]
        if counts.pop(key, None) != int(pair["n_sites"]):
            raise ValueError(f"09c 关系与位点数不符 {key}")
    if counts:
        raise ValueError("09c 位点缺少对应关系")


def match(xlist, p):
    exact = [x for x in xlist if x["anchor"] == str(p)]
    if len(exact)>1:
        raise ValueError("同序列、转录本、坐标有多个投票结果")
    if exact:
        return exact[0]["tier"],exact[0]["tools"]
    if any(x["projected_10"]==str(p) for x in xlist):
        return "NONCANONICAL",""
    if any(x["anchor"] and abs(int(x["anchor"])-p)==1 for x in xlist):
        return "NEAR_1NT",""
    for x in xlist:
        for interval in x["intervals"].split(";"):
            start,end = map(int,interval.split("-"))
            if start<=p<=end:
                return "REGION_ONLY",""
    return "PARE_ONLY",""


def strength(tier, category, u, maximum):
    # U 是同库、同转录本、可唯一定位到一个基因和切割键的 read 数。
    if tier not in ("T1","T2") or u==0:
        return "E3"
    if category in (0,1) and u>=2 and u==maximum:
        return "E1"
    return "E2"


def assignment(ids, guides):
    if len(ids)==1:
        return "UNIQUE_QUERY"
    labels = {guides[s]["families"] for s in ids}
    if len(labels)==1 and all(label and not re.search("[,;|]",label) for label in labels):
        return "SHARED_FAMILY"
    return "SHARED_SET"


def official(lib, group, tx, guide_ids, sites):
    src = Path("10c") / lib
    records, = rows(src/"summary.tsv")
    tags, = rows(Path("10b") / lib / "summary.tsv")
    if records["library"] != lib or tags["library"] != lib or records["tag_types"] != tags["distinct"]:
        raise ValueError(f"{lib} 的 10b 和 10c 文库或标签数不符")
    path, = (src/"official").glob("*.csv")
    observations = []
    with path.open(encoding="utf-8-sig",newline="") as f:
        for r in csv.DictReader(f,strict=True):
            m = re.sub(r"\s*\(\d+\)\s*$","",r["Short Read ID"].strip().lstrip(">"))
            guide = guide_ids[m]
            sid = guide["sequence_id"]
            tr = tx[r["Gene ID"].strip().lstrip(">").split()[0]]
            t,p = tr["transcript_id"],int(r["Cleavage Position"])
            key = bond(tr,p)
            tier,tools = match(sites[sid,t],p)
            duplex = r["Duplex"].splitlines()
            if len(duplex)!=3 or re.sub("[^ACGTU]","",duplex[0]).replace("U","T")!=guide["sequence"]:
                raise ValueError(f"配对展示与成熟序列不符 {lib} {m}")
            item = dict(library=lib,group=group,record_id=r["Record ID"],sequence_id=sid,
                grade=guide["grade"],gene_id=tr["gene_id"],transcript_id=t,position=p,genomic_bond=key,
                match=tier,tools=tools,category=int(r["Category"]),raw=int(float(r["Fragment Abundance"])),
                software_weighted=r["Weighted Fragment Abundance"],score=r["Alignment Score"],
                mfe_ratio=r["MFE Ratio"],p_nominal=r["p-value"],duplex=" / ".join(duplex))
            observations.append(item)
    indexed(observations, "record_id")
    if len(observations)!=int(records["records"]) or int(records["queries"])!=len(guide_ids):
        raise ValueError(f"搜索结果不完整 {lib}")
    return observations


def audit_peaks(lib, observations, out):
    # 使用完整转录本的唯一定位峰重新检查峰高，不改写 PAREsnip2 的类别或 P 值。
    selected = {(r["transcript_id"],r["position"]) for r in observations}
    found, maxima = {}, defaultdict(int)
    with gzip.open(Path("10d")/lib/"profiles.tsv.gz","rt") as f:
        for r in csv.DictReader(f,delimiter="\t"):
            t,p,u = r["transcript_id"],int(r["position"]),int(r["U"])
            maxima[t] = max(maxima[t],u)
            if (t,p) in selected:
                found[t,p] = r
            if t in out["transcripts"]:
                out["plot"].write(f'{lib}\t{t}\t{p}\t{r["raw"]}\t{u}\t{r["W_compatible"]}\n')
    for r in observations:
        t = r["transcript_id"]
        x = found[t,r["position"]]
        if r["raw"]!=int(x["raw"]):
            raise ValueError(f"独立比对和 PAREsnip2 的原始丰度不等 {r}")
        u = int(x["U"])
        r.update(U=u,tx_weighted=x["tx_weighted"],W_compatible=x["W_compatible"],max_U=maxima[t],
                 unique_peak=int(u>=2 and u==maxima[t]),evidence=strength(r["match"],r["category"],u,maxima[t]),
                 location=("NO_UNIQUE" if not u else "MIXED" if u<r["raw"] else "UNIQUE"))


def site_totals(lib):
    # 一条标签若有多个可能上游，不向其中任何一条键分配 W。端点总量另表保留。
    from itertools import groupby
    totals = defaultdict(lambda: [0,0,0.0,0])
    with gzip.open(Path("10d")/lib/"tag_hits.tsv.gz","rt") as f:
        for tag, group in groupby(csv.DictReader(f,delimiter="\t"),lambda r:r["tag"]):
            seen = defaultdict(set)
            for hit in group:
                if hit["library"] != lib:
                    raise ValueError(f"10d 标签来自其他文库 {lib}")
                seen[hit["endpoint"]].add(hit["upstream"])
            n = int(hit["count"])
            for end,lefts in seen.items():
                chrom,base = end.rsplit(":",1)
                for left in lefts:
                    if not left:
                        continue
                    a = totals[f"{chrom}:{left}>{base}"]
                    a[0] += n
                    a[1] += n if hit["status"]=="unique" else 0
                    a[2] += n/len(seen) if len(lefts)==1 else 0
                    a[3] += n if len(lefts)>1 else 0
    return totals
