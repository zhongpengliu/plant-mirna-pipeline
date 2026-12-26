"""分来源的序列组成比较。技术来源不参与生物学重复计数。"""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import re

import numpy as np
from markers import DB, table, write_table


def families(text):
    """仅用于合并标签或屏蔽同名家族的影响，不能据此判断物种。"""
    return set(re.findall(r"(?:^|[-,\s])(?:mir-?(\d+)|let-?(\d+))", text.lower()))


def family_name(names):
    labels = sorted("miR-"+m if m else "let-"+l for m,l in families(names))
    return "|".join(labels) if labels else "other"


def vectors():
    # sources 与 markers 列表锁定矩阵顺序。未出现的序列计零。
    rows = list(table("counts/source.tsv"))
    meta = list(table("counts/markers.tsv"))
    keys = {(r["sample"],r["source"]):i for i,r in enumerate(rows)}
    seqs = {r["sequence"]:j for j,r in enumerate(meta)}
    matrix = np.zeros((len(rows),len(meta)), dtype=np.int64)
    for r in table("counts/sequences.tsv"):
        matrix[keys[r["sample"],r["source"]],seqs[r["sequence"]]] += int(r["reads"])
    return rows, meta, matrix


def panels(meta):
    # 宽口径、具有核基因组支持的子集及去掉焦点家族后的子集，同时保留原始矩阵。
    focus = set()
    for m in meta:
        focus.update(families(m["focus"]))
    excluded = {m["mature_id"] for m in meta if m["focus"]}
    if focus:
        for a in table(DB/"miRNA/annotation.tsv"):
            if families(a["label"]+","+a["family"]) & focus:
                excluded.add(a["sequence_id"])
    masks = {
        "animal": [r["metazoa_only"]=="1" for r in meta],
        "mature": [bool(r["mature_id"]) for r in meta],
        "plant_panel": [r["plant_panel"]=="1" for r in meta],
        "extra": [bool(r["extra_id"]) for r in meta],
    }
    if excluded:
        masks["without_focus"] = [m["plant_panel"]=="1" and m["mature_id"] not in excluded for m in meta]
    return {k:np.asarray(v,bool) for k,v in masks.items() if any(v)}


def profile(x, y, rng=None):
    """组成总变差用每个集合内部份额。双零不参与相关性计算。"""
    expressed = (x+y)>0
    x, y = x[expressed], y[expressed]
    a, b = int(x.sum()), int(y.sum())
    result = [a,b,len(x),int(np.count_nonzero(x*y))]
    if not min(a,b):
        return result + ["NA"]*5
    p, q = x/a, y/b
    lx, ly = np.log2(1+p*1e6), np.log2(1+q*1e6)
    corr = np.corrcoef(lx,ly)[0,1] if len(x)>1 and np.ptp(lx) and np.ptp(ly) else None
    tv = np.abs(p-q).sum()/2
    result += [round(float(tv),8), round(float(corr),8) if corr is not None else "NA"]
    if rng is None:
        return result + ["NA"]*3
    # 固定观察到的两个读数总量，合池后无放回拆分。只给出读数抽样下的描述范围。
    pool = x+y
    draws = rng.multivariate_hypergeometric(pool, a, size=500)
    distances = np.abs(draws/a-(pool-draws)/b).sum(axis=1)/2
    return result+list(np.round(np.quantile(distances,[.025,.5,.975]),8))


def comparisons(rows, matrix, masks):
    rng = np.random.default_rng(1623)
    for i,j in combinations(range(len(rows)),2):
        a,b = rows[i],rows[j]
        paired = a["sample"]==b["sample"]
        if "UNKNOWN" in (a["source"],b["source"]):
            continue
        if not paired and a["source"] != b["source"]:
            continue
        kind = "same_sample" if paired else "same_source"
        for k,mask in masks.items():
            yield [kind,a["sample"],a["source"],b["sample"],b["source"],k,int(mask.sum()),
                   *profile(matrix[i,mask],matrix[j,mask],rng if paired else None)]


def grouped(meta, idx, key):
    result = defaultdict(list)
    for i in idx:
        result[key(meta[i])].append(i)
    return result


def main():
    out = Path("comparison")
    out.mkdir()
    rows, meta, matrix = vectors()
    masks = panels(meta)
    near = Path("near/evidence.tsv")
    strict = None
    if near.exists():
        evidence = {r["sequence"]:r["no_alternative_le1"] for r in table(near)}
        if evidence.keys() != {m["sequence"] for m in meta if m["metazoa_only"]=="1"}:
            raise ValueError("近似匹配表与本次候选不一致")
        strict = np.array([evidence.get(m["sequence"])=="1" for m in meta], bool)
    animal = np.where([m["metazoa_only"]=="1" for m in meta])[0]
    names = grouped(meta,animal,lambda m:family_name(m["animal_names"]))
    cores = grouped(meta,[i for i,r in enumerate(meta) if r["core_clade"]],
                    lambda m:(m["core_clade"],m["core_family"]))
    rates, focus_rows, family_rows, core_rows = [], [], [], []
    for r, vec in zip(rows,matrix):
        for name in ["animal","mature","plant_panel","extra"]:
            if int(r[name]) != int(vec[masks[name]].sum() if name in masks else 0):
                raise ValueError(f"{r['sample']} {name} 分来源计数不符")
        key = [r["sample"],r["source"]]
        total = int(r["clean"])
        n = int(r["animal"])
        pct = lambda number: f"{100*number/total:.7f}"
        n_strict = int(vec[strict].sum()) if strict is not None else None
        rates.append(key+[total,int(r["genome"]),pct(int(r["genome"])),int(r["no_reference"]),
                          n,pct(n),np.count_nonzero(vec[animal]),r["shared"],
                          n_strict if strict is not None else "NA",pct(n_strict) if strict is not None else "NA",
                          r["mature"],r["plant_panel"],r["extra"]])
        for i,m in enumerate(meta):
            if m["focus"]:
                cnt = int(vec[i])
                if cnt != int(r[m["focus"]]):
                    raise ValueError("关注序列计数不符")
                panel = int(r["plant_panel"])
                focus_rows.append(key+[m["focus"],m["sequence"],cnt,round(1e6*cnt/total,4),
                                       round(100*cnt/panel,6) if panel and m["plant_panel"]=="1" else "NA"])
        for name, ix in sorted(names.items()):
            count = int(vec[ix].sum())
            if count:
                family_rows.append(key+[name,count,round(1e6*count/total,4)])
        for label, ix in sorted(cores.items()):
            core_rows.append(key+[*label,int(vec[ix].sum()),sum(int(vec[j]) for j in ix if j in animal)])
    write_table(out/"rates.tsv","sample source clean genome genome_pct unmatched animal animal_pct animal_distinct shared strict strict_pct mature plant_panel extra",rates)
    write_table(out/"focus.tsv","sample source name sequence reads clean_RPM panel_pct",focus_rows)
    write_table(out/"animal_families.tsv","sample source family reads clean_RPM",family_rows)
    write_table(out/"cores.tsv","sample source clade family core_reads also_animal",core_rows)
    write_table(out/"profiles.tsv","contrast sample_a source_a sample_b source_b set n_features reads_a reads_b union common TV log_rpm_r split025 split50 split975",
                comparisons(rows,matrix,masks))
    write_table(out/"panels.tsv","sequence "+" ".join(masks),
                ([r["sequence"],*[int(v[i]) for v in masks.values()]] for i,r in enumerate(meta)))
    print("sources",len(rows),"profiles",{k:int(v.sum()) for k,v in masks.items()})


if __name__=="__main__":
    main()
