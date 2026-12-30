"""07a 读取 05b 序列和 06 结果。S 按完整序列分级，L 按这套双臂在该位置的证据分级。"""
from collections import Counter, defaultdict
from pathlib import Path

from tables import indexed, new_folder, table, write
from full_catalog import full_catalog


LOCATION = {"local_support_limited", "unique_or_strand_limited"}
BOUNDARY = ("conflict_id guide_difference candidate_count pass_count replicated_count "
            "unscored_count candidate_ids replicated_ids").split()


def check_boundary(d, pairs):
    """核对 06c 传来的比较范围及有效模型。不能把其他位点的优先模型借来支持本位点。"""
    key = d["duplex_id"]
    if not all(k in d for k in BOUNDARY):
        raise ValueError((key, "缺少边界证据，请先用配套版本完成 06c"))
    ids = d["candidate_ids"].split(",")
    if key not in ids or len(set(ids)) != len(ids) or not set(ids) <= pairs.keys():
        raise ValueError((key, "相邻候选编号错误"))
    rows = [pairs[k] for k in ids]
    for peer in rows:
        if (key not in peer["candidate_ids"].split(",") or peer["conflict_id"] != d["conflict_id"]
                or (peer["locus_id"] != d["locus_id"] and not d["conflict_id"])):
            raise ValueError((key,peer["duplex_id"],"直接相邻关系不对称或冲突组不符"))
    strong = [r["duplex_id"] for r in rows if r["result"] == "Pass"
              and int(r["exact_n"]) >= (4 if r["long_review"] == "1" else 2)]
    missing = sum(r["result"] == "NOT_SCORED" for r in rows)
    if (len(ids) != int(d["candidate_count"]) or missing != int(d["unscored_count"])
            or sum(r["result"] == "Pass" for r in rows) != int(d["pass_count"])
            or len(strong) != int(d["replicated_count"]) or join(strong) != d["replicated_ids"]):
        raise ValueError((key, "06c 相邻模型的评分或重复证据不符"))
    preferred = strong[0] if len(strong) == 1 and not missing and pairs[strong[0]]["locus_id"] == d["locus_id"] else ""
    if d["preferred"] != preferred:
        raise ValueError((key, "06c 优先边界与直接相邻证据不符"))


def local_only(pair):
    return pair["tier"] == "Tier2" and pair["reasons"] in LOCATION


def locus_grade(pair):
    # 以双臂在同一文库内的加工复现和唯一定位锚点为准。不得跨位点相加。
    if pair["result"] == "NOT_SCORED" or pair["anchored_n"] in ("", "NA"):
        return "NA"
    n = 4 if pair["long_review"] == "1" else 2
    exact, placed, anchored = (int(pair[k]) for k in ("exact_n","placed_n","anchored_n"))
    if not 0 <= anchored <= placed <= exact:
        raise ValueError((pair["duplex_id"], "定位复现库数矛盾"))
    # 结构失败仍可能有可定位的小 RNA。L1 仅说明该位置有重复支持。
    if anchored >= n:
        return "L1"
    return "L2" if exact >= n else "L3"


def arm_grade(pair, side):
    if pair["result"] != "Pass":
        return "S3"
    # 继承06的全部非定位门槛，不能把两个不合格 D 的证据拼起来。
    if pair["dominant"] == side and (pair["tier"] == "Tier1" or local_only(pair)):
        if (pair["stable"] != "1" or int(pair["exact_n"]) < 2 or
                pair["guide_id"] != pair[side+"_id"] or len(pair[side+"_seq"]) not in (20, 21, 22)
                or pair["preferred"] != pair["duplex_id"]):
            raise ValueError((pair["duplex_id"], "06 分级和优势臂不一致"))
        return "S1"
    return "S2"


def join(values):
    return ",".join(sorted(set(values)))


def links(pairs, seqs, windows, order):
    # 每条关联只保存证据，不复制表达量。5p/3p 已按转录方向定义。
    rows = []
    keep = ("duplex_id locus_id chrom strand tier reasons result flags representative preferred boundary "
            "dominant strict_n exact_n placed_n anchored_n anchored_samples median_p0 median_p1 "
            "te te24 long_review").split() + BOUNDARY
    for key, d in pairs.items():
        check_boundary(d, pairs)
        if len(windows[key]) != int(d["submitted"]) or (d["representative"] and d["representative"] not in windows[key]):
            raise ValueError((key, "06 评分窗口不完整"))
        for arm in ("5p", "3p"):
            sid = d[arm+"_id"]
            start, end = d[arm+"_start"], d[arm+"_end"]
            seq = d[arm+"_seq"]
            if (seq != seqs[sid]["sequence"] or int(end)-int(start)+1 != len(seq) or
                    d[arm+"_reads"] != seqs[sid]["clean_total"]):
                raise ValueError((key, arm, "序列或坐标与05不符"))
            rows.append(dict(sequence_id=sid, arm=arm, start=start, end=end,
                arm_grade=arm_grade(d,arm), locus_grade=locus_grade(d), local_only=int(local_only(d)),
                wins=d["wins_"+arm], preferred_pair=int(d["preferred"]==key),
                order_sensitive=order[key]["order_sensitive"] if order else "NA",
                windows=join(windows[key]), **{name:d[name] for name in keep}))
    return rows


def sequence_record(s, hits, ref):
    sid, seq = s["sequence_id"], s["sequence"]
    if (not seq or set(seq)-set("ACGT") or seq != ref["sequence"] or
            len(seq) != int(s["length"]) or not hits or
            {h["locus_id"] for h in hits} != set(s["loci"].split(",")) or
            {h["duplex_id"] for h in hits} != set(s["duplexes"].split(","))):
        raise ValueError((sid,"完整臂与来源不一致"))
    # 同一个 S 只取最强的一套臂证据。其他来源仍逐条见 mirna_loci.tsv。
    core = [h for h in hits if h["arm_grade"] == "S1"]
    grade = min(h["arm_grade"] for h in hits)
    if grade == "S1" and int(s["detected_libraries"]) < 2:
        raise ValueError((sid, "核心产物缺少重复检出"))
    return dict(sequence_id=sid, sequence=seq, length=s["length"], sequence_grade=grade,
        detection="DETECTED" if int(s["clean_total"]) else "NOT_DETECTED",
        clean_total=s["clean_total"], detected_libraries=s["detected_libraries"],
        core_pairs=join(h["duplex_id"] for h in core),
        tier1_guides=join(h["duplex_id"] for h in core if h["tier"]=="Tier1"),
        local_only_guides=join(h["duplex_id"] for h in core if h["local_only"]),
        arms=join(h["arm"] for h in hits),
        repeated_wins=join(h["duplex_id"] for h in hits if h["result"]=="Pass" and
                           int(h["wins"]) >= (4 if len(seq) in (23,24) else 2)),
        locus_grades=join(h["locus_grade"] for h in hits), genome_loci=s["genome_loci"],
        precursor_count=s["precursor_count"], arm_site_count=s["arm_site_count"],
        locus_count=s["locus_count"], loci=s["loci"], duplexes=s["duplexes"],
        order_sensitive=join(h["duplex_id"] for h in hits if h["order_sensitive"]=="1"),
        homology=ref["homology"], families=ref["families"], reference_ids=ref["mature_ids"],
        nc_types=s["nc_types"], te=join(h["te"] for h in hits))


def order_check(pairs):
    # 整项可选，已产生结果目录时不能把缺表或异常值当作未评估。
    path = Path("../06/order_check/duplex.tsv")
    if not path.parent.exists() and not path.parent.is_symlink():
        return {}
    order = indexed(path, "duplex_id")
    if pairs.keys() != order.keys() or any(
            order[k]["order_sensitive"] not in ("0", "1") or
            any(order[k][col] != v for col, v in d.items()) for k, d in pairs.items()):
        raise ValueError("顺序对照与正式 06 不配套")
    return order


def main():
    out = new_folder("07a")
    seqs = indexed("../05/05b/sequences.tsv", "sequence_id")
    pairs = indexed("../06/06c/duplex.tsv", "duplex_id")
    refs = indexed("../06/06c/homology.tsv", "sequence_id")
    if len({s["sequence"] for s in seqs.values()}) != len(seqs) or refs.keys() != seqs.keys():
        raise ValueError("重复完整序列或同源注释不全")
    # 可选顺序复核只显示标记，不改变官方结果。
    order = order_check(pairs)
    windows = defaultdict(list)
    for w in indexed("../06/06b/windows.tsv", "mirscore_id").values():
        key = w["duplex_id"]
        if any(w[col]!=pairs[key][col] for col in ("locus_id","5p_id","3p_id")):
            raise ValueError((key,"窗口归属错误"))
        windows[key].append(w["mirscore_id"])
    rows = links(pairs, seqs, windows, order)
    by_seq = defaultdict(list)
    for r in rows:
        by_seq[r["sequence_id"]].append(r)
    features = [sequence_record(s,by_seq[k],refs[k]) for k,s in seqs.items()]
    combined,scope = full_catalog(features,pairs)
    if scope:
        write(out/"reference_scope.tsv",scope)
    write(out/"sequence_evidence.tsv",combined)
    print("总目录",len(combined),"仅成熟体参考且无双臂",len(combined)-len(features))
    write(out/"mirna_sequences.tsv",features)
    write(out/"mirna_loci.tsv",rows)
    with (out/"mirna.fa").open("x") as fa:
        for sid,s in seqs.items():
            print(">"+sid, s["sequence"], sep="\n",file=fa)
    print("完整序列",len(features),Counter(r["sequence_grade"] for r in features))
    print("双臂组合",len(pairs),Counter(locus_grade(d) for d in pairs.values()),"臂关联",len(rows))
    print("仅定位受限", sum(map(local_only,pairs.values())), "对，涉及",
          sum(bool(f["local_only_guides"]) for f in features), "条优势臂")
    print("07a 结束。查看 mirna_sequences.tsv 和 mirna_loci.tsv。")


if __name__ == "__main__":
    main()
