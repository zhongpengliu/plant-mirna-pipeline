"""07c 逐格核对 05、06 和 07。分级互斥，同一条臂的多个来源不参与求和。"""
from collections import Counter, defaultdict

from tables import fasta, indexed, new_folder, table, write
from quantify import libraries
from report import render
from full_catalog import check_full
from catalog import BOUNDARY, check_boundary, join, order_check


def check_cells(info, features, counts, rpm, seqs):
    if not (seqs.keys() == features.keys() == counts.keys() == rpm.keys()):
        raise ValueError("05 和 07 编号不一致")
    if len({f["sequence"] for f in features.values()}) != len(features):
        raise ValueError("重复完整序列")
    for k, r in features.items():
        if seqs[k]["sequence"]!=r["sequence"] or r["sequence_grade"] not in ("S1","S2","S3"):
            raise ValueError((k,"序列或等级错误"))
        for m in (counts,rpm):
            if list(m[k]) != ["sequence_id", *info]:
                raise ValueError((k,"矩阵样本或列顺序错误"))
        for s,row in info.items():
            n = int(counts[k][s])
            if n<0 or n!=int(seqs[k][s]) or rpm[k][s]!=f'{n*1e6/int(row["clean"]):.8f}':
                raise ValueError((k,s,"计数或 RPM 错误"))
        observed = [int(counts[k][s]) for s in info]
        if (sum(observed)!=int(r["clean_total"]) or sum(n>0 for n in observed)!=int(r["detected_libraries"])
                or (r["detection"],r["sequence_grade"])==("NOT_DETECTED","S1")
                or r["detection"]!=("DETECTED" if any(observed) else "NOT_DETECTED")):
            raise ValueError((k,"检出状态或汇总错误"))


def check_links(links, features, counts, info):
    pairs = indexed("../06/06c/duplex.tsv","duplex_id")
    order = order_check(pairs)
    for d in pairs.values():
        check_boundary(d, pairs)
    seen, group = set(), defaultdict(list)
    for h in links:
        sid, key, arm = h["sequence_id"],h["duplex_id"],h["arm"]
        d = pairs[key]
        expected = order[key]["order_sensitive"] if order else "NA"
        if (h["order_sensitive"] != expected or h["te"] != d["te"] or h["te24"] != d["te24"]):
            raise ValueError((key,arm,"可选顺序对照或重复注释与 06 不符"))
        if any(h.get(field)!=d[field] for field in ["boundary","preferred",*BOUNDARY]):
            raise ValueError((key,arm,"07a 边界证据与 06c 不符"))
        if ((key,arm) in seen or d[arm+"_id"]!=sid or d[arm+"_seq"]!=features[sid]["sequence"]
                or d["locus_id"]!=h["locus_id"] or d[arm+"_start"]!=h["start"] or d[arm+"_end"]!=h["end"]):
            raise ValueError((key,arm,"重复或位置不符"))
        seen.add((key,arm))
        group[sid].append(h)
    if seen!={(k,arm) for k in pairs for arm in ("5p","3p")}:
        raise ValueError("缺少候选臂")
    for sid,f in features.items():
        h = group[sid]
        if join(r["duplex_id"] for r in h if r["order_sensitive"]=="1")!=f["order_sensitive"]:
            raise ValueError((sid,"顺序对照与序列汇总不符"))
        if (len({r["locus_id"] for r in h})!=int(f["locus_count"]) or
                len({(r["chrom"],r["strand"],r["start"],r["end"]) for r in h})!=int(f["arm_site_count"]) or
                min(r["arm_grade"] for r in h)!=f["sequence_grade"]):
            raise ValueError((sid,"多来源合并不一致"))
    # 比较每个评分窗口中的精确端点，不能把不同窗口的命中相加。
    windows = indexed("../06/06b/windows.tsv", "mirscore_id")
    checked = set()
    for r in table("../06/06b/libraries.tsv"):
        w,s,d = r["mirscore_id"],r["sample"],r["duplex_id"]
        if ((w,s) in checked or w not in windows or windows[w]["duplex_id"]!=d or
                s not in info or r["group"]!=info[s]["group"]):
            raise ValueError((w,s,"06b 窗口与样本不符"))
        checked.add((w,s))
        for arm in ("5p","3p"):
            sid = pairs[d][arm+"_id"]
            if int(r["exact_"+arm])!=int(counts[sid][s]):
                raise ValueError((w,s,sid,"窗口全长端点计数不一致"))
    if len(checked)!=len(windows)*len(info):
        raise ValueError("06b 逐库核验不完整")
    return len(checked)*2


def summarize(info, features, counts):
    rows = []
    for s,row in info.items():
        clean = int(row["clean"])
        reads, detected = Counter(), Counter()
        for k,f in features.items():
            grade = f["sequence_grade"]
            n = int(counts[k][s])
            reads[grade] += n
            detected[grade] += int(n>0)
        total = sum(reads.values())
        if total>clean:
            raise ValueError((s,"候选总数超出 Clean 总数"))
        record = dict(sample=s, group=row["group"], clean=clean, exact=total,
                      other_clean=clean-total, detected=sum(detected.values()))
        for g in ("S1","S2","S3"):
            record[g+"_reads"] = reads[g]
            record[g+"_detected"] = detected[g]
            record[g+"_pct_clean"] = round(100*reads[g]/clean,6)
        rows.append(record)
    return rows


def main():
    out = new_folder("07c")
    info,_ = libraries()
    features = indexed("07a/mirna_sequences.tsv","sequence_id")
    links = table("07a/mirna_loci.tsv")
    counts = indexed("07b/counts.tsv","sequence_id")
    rpm = indexed("07b/rpm.tsv","sequence_id")
    seqs = indexed("../05/05b/sequences.tsv","sequence_id")
    if fasta("07a/mirna.fa")!={k:r["sequence"] for k,r in features.items()}:
        raise ValueError("FASTA 序列与表格不一致")
    check_cells(info,features,counts,rpm,seqs)
    all_summary,scope = check_full(info,features,counts,rpm)
    write(out/"summary_all.tsv",all_summary)
    n = check_links(links,features,counts,info)
    summary = summarize(info,features,counts)
    write(out/"summary.tsv",summary)
    total = indexed("07a/sequence_evidence.tsv","sequence_id")
    view = {k:{**features.get(k,{}),**r} for k,r in total.items()}
    render(out/"report.html",view,links,indexed("07b/counts_all.tsv","sequence_id"),summary,scope)
    print("逐库核对总目录",len(view)*len(info),"格，含仅参考",len(view)-len(features),"条")
    print("05 逐格核验",len(counts)*len(info),"06b 窗口精确计数核验",n,"臂记录",len(links))
    print("全部候选精确 reads",sum(r["exact"] for r in summary),"核心",sum(r["S1_reads"] for r in summary))
    print("07c 结束。查看 summary.tsv 和 report.html。")


if __name__ == "__main__":
    main()
