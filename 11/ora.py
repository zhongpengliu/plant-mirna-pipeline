"""逐比较、集合、方向和功能库做超几何上尾检验，BH 包括零命中条目。"""
from collections import Counter
from scipy.stats import hypergeom, false_discovery_control


def panels(data):
    regular = [r for r in data if str(r["background"])=="1"]
    extra = [r for r in data if r["grade"]=="S2" and r["tier"]=="T1" and r["status"]=="OK"]
    def selected(block):
        return [r for r in block if r["call"] in {"UP","DOWN"}]
    yield "MAIN",regular,selected(regular),""
    supported = [r for r in regular if r["evidence"] in ("E1","E2")]
    yield "CLEAVAGE",supported,selected(supported),""
    if all(x["depth_check"] for x in selected(regular)):
        yield "CLEAN_ROBUST",regular,[x for x in selected(regular) if x["depth_check"]=="KEPT"],""
    specific = [r for r in regular if str(r["unshared_T1"])=="1"]
    yield "UNSHARED",specific,selected(specific),""
    yield "S2",extra,selected(extra),""
    yield "S1_S2",regular+extra,selected(regular+extra),""
    degree = Counter(r["sequence_id"] for r in selected(extra))
    if degree:
        # 每个比较按该比较的 S2 差异靶基因数定义首位，平局按 ID。背景同时去掉该序列。
        top = min(degree,key=lambda q:(-degree[q],q))
        reduced = [x for x in extra if x["sequence_id"]!=top]
        yield "S2_MINUS_TOP",reduced,selected(reduced),top


def test_set(available, terms, front, labels, min_size=3):
    background = set(available)
    foreground = set(front)
    if not foreground<=background:
        raise ValueError("前景超出背景")
    N,n = len(background),len(foreground)
    records = []
    if not n or n==N:
        return records
    for key,genes in sorted(terms.items()):
        annotated = genes & background
        K = len(annotated)
        if K<min_size:
            continue
        overlap = sorted(annotated & foreground)
        k = len(overlap)
        records.append(dict(term_id=key,term_name=labels[key],N=N,n=n,K=K,k=k,fold=k*N/(n*K),
                            genes=";".join(overlap)))
    if records:
        p = hypergeom.sf([r["k"]-1 for r in records],N,[r["K"] for r in records],n)
        q = false_discovery_control(p,method="bh")
        for r,a,b in zip(records,p,q):
            r.update(p=float(a),padj=float(b))
    return sorted(records,key=lambda x:(x["padj"],x["p"],x["term_id"]))
