"""06b 从官方比对逐文库复核，再从 04 的基因组比对核查定位。"""
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

from tables import fasta, indexed, table, write

INPUT = Path("06a/inputs")
SCORES = Path("06a/mirscore")
SIDES = ("5p", "3p")


def invalid_structure(score):
    """解析分号分隔的完整标记。只接受官方结构失败，不能用相似文字跳过计数。"""
    return "Hairpin structure invalid" in score["flags"].split(";")


def bounds(row, side):
    return int(row[side+"_start"]), int(row[side+"_end"])


def fraction(n, total):
    return round(100*n/total, 6) if total else "NA"


def ends(hits, arms):
    """hits 是 (起点,终点) → 数量，1-based 闭区间。计数以比对为单位。"""
    counts = Counter()
    for (left, right), n in hits.items():
        counts["all"] += n
        for side, (start, end) in arms.items():
            if start-1 <= left and right <= end+1:
                counts["box_"+side] += n
            if abs(left-start) <= 1 and abs(right-end) <= 1:
                counts["near_"+side] += n
            if left == start and right == end:
                counts["exact_"+side] += n
    return counts


def qualifies(a, b, total):
    # 先做整数比较，再四舍五入展示，避免临界值改变判定。
    return a > 0 and b > 0 and a+b >= 10 and 4*(a+b) >= 3*total


def metrics(counts):
    total = counts["all"]
    a, b = counts["near_5p"], counts["near_3p"]
    x, y = counts["exact_5p"], counts["exact_3p"]
    return dict(all_reads=total, near_5p=a, near_3p=b, exact_5p=x, exact_3p=y,
                p0=fraction(x+y, total), p1=fraction(a+b, total),
                strict=int(qualifies(a, b, total)), exact_both=int(x > 0 and y > 0))


def alignments(libraries, windows):
    import pysam
    hits = defaultdict(Counter)
    with pysam.AlignmentFile(SCORES/"alignments/merged.bam", "rb") as bam:
        if {g["ID"] for g in bam.header["RG"]} != libraries.keys() or set(bam.references) != windows.keys():
            raise ValueError("miRScore BAM 文库或窗口清单不符")
        for read in bam.fetch(until_eof=True):
            if not read.is_unmapped and not read.is_reverse:
                key = read.reference_name, read.get_tag("RG")
                hits[key][read.reference_start+1, read.reference_end] += 1
    return hits


def intervals(w, d, precursor):
    arms = {}
    for side in SIDES:
        pos = int(w[side+"_pos"])
        seq = d[side+"_seq"]
        start, end = bounds(d, side)
        # 在负链上，5′ 端对应较大的基因组坐标。
        expected = start-int(w["submitted_start"])+1 if d["strand"] == "+" else int(w["submitted_end"])-end+1
        if pos != expected or precursor[pos-1:pos-1+len(seq)] != seq or w[side+"_id"] != d[side+"_id"]:
            raise ValueError((w["mirscore_id"], side, "05c 与 05b 不一致"))
        arms[side] = pos, pos+len(seq)-1
    if arms["5p"][1] >= arms["3p"][0]:
        raise ValueError("双臂相交")
    return arms


def official_side(score, d, arms, precursor):
    # 官方汇总 CSV 可能按丰度互换主臂，reads.csv 仍按提交顺序。
    if score["precSeq"].replace("U", "T") != precursor:
        raise ValueError((score["name"], "前体不符"))
    if score["msStart"] in ("NA", ""):
        if score["result"] == "Pass":
            raise ValueError((score["name"], "通过但缺臂"))
        return ""
    positions = {}
    for label in ("m", "ms"):
        pos = tuple(int(float(score[label+k])) for k in ("Start", "Stop"))
        positions[pos] = score[label+"Seq"].replace("U", "T")
    if positions != {arms[side]: d[side+"_seq"] for side in SIDES}:
        raise ValueError((score["name"], "官方输出的双臂与输入不一致"))
    return "5p" if int(float(score["mStart"])) == arms["5p"][0] else "3p"


def check_counts(row, counts):
    a, b, total = counts["box_5p"], counts["box_3p"], counts["all"]
    if (a, b, total) != tuple(int(row[k]) for k in ("mReads", "msReads", "allReads")):
        raise ValueError((row, "官方计数与 BAM 不一致", counts))
    p = round(100*((a+b)/total), 2) if total else 0
    passed = a > 0 and b > 0 and a+b >= 10 and p >= 75
    if float(row["precision"]) != p or row["result"] != ("Pass" if passed else "Fail"):
        raise ValueError((row, "官方精确度或文库结果不一致"))


def summarize(rows):
    good = [r for r in rows if r["strict"]]
    both = [r for r in good if r["exact_both"]]
    official = [r for r in rows if r["read_result"] == "Pass"]
    return dict(official_n=len(official), official_samples=",".join(r["sample"] for r in official),
                strict_n=len(good), strict_samples=",".join(r["sample"] for r in good),
                exact_n=len(both), exact_samples=",".join(r["sample"] for r in both),
                median_p1=median(r["p1"] for r in good) if good else "NA",
                median_p0=median(r["p0"] for r in good) if good else "NA")


def processing(windows, libraries, duplexes, sequences):
    hairpins = fasta(INPUT/"hairpin.fa")
    scores = indexed(SCORES/"miRScore_results.csv", "name")
    if scores.keys() != windows.keys():
        raise ValueError("官方评分不全，停止分级")
    official = table(SCORES/"reads.csv")
    by_lib = {(r["miRNA"], r["library"]): r for r in official}
    if len(by_lib) != len(official):
        raise ValueError("重复的窗口与文库组合")
    hits = alignments(libraries, windows)
    evidence, summary = [], []
    for key, w in windows.items():
        d, score = duplexes[w["duplex_id"]], scores[key]
        arms = intervals(w, d, hairpins[key])
        side = official_side(score, d, arms, hairpins[key])
        if score["result"] not in ("Pass", "Fail"):
            raise ValueError((key, score["result"]))
        rows = []
        for lib, info in libraries.items():
            sample = info["sample"]
            r = by_lib.pop((key, lib), None)
            c = ends(hits[key, lib], arms)
            if r and invalid_structure(score):
                raise ValueError((key, lib, "无效结构却有官方逐库计数"))
            if r:
                check_counts(r, c)
            elif score["result"] != "Fail" or not invalid_structure(score):
                raise ValueError((key, lib, "无逐库数据"))
            # 每一条完全同序 read 必须完整命中该前体。按窗口单独对账，不能跨窗口相加。
            for arm in SIDES:
                seq = sequences[d[arm+"_id"]]
                if seq["sequence"] != d[arm+"_seq"] or c["exact_"+arm] != int(seq[sample]):
                    raise ValueError((key, sample, arm, "精确读数与 05b 不符"))
            rows.append(dict(mirscore_id=key, duplex_id=d["duplex_id"], locus_id=d["locus_id"],
                             sample=sample, group=info["group"], box_5p=c["box_5p"], box_3p=c["box_3p"],
                             official_precision=r["precision"] if r else "NA",
                             read_result=r["result"] if r else "NOT_SCORED", **metrics(c)))
        missing = sum(r["read_result"] == "NOT_SCORED" for r in rows)
        if missing not in (0, len(rows)):
            raise ValueError((key, "仅部分文库缺失，不能按整窗结构无效处理"))
        evidence.extend(rows)
        stats = summarize(rows)
        if score["result"] == "Pass" and (not stats["official_n"] or
                stats["official_n"] != int(float(score["numLibraries"]))):
            raise ValueError((key, "官方通过文库数不符"))
        summary.append(dict(**w, result=score["result"], flags=score["flags"], official_arm=side,
                            precision=score["precision"], mismatches=score["mismatches"],
                            bulges=score["bulges"], **stats))
    if by_lib:
        raise ValueError("reads.csv 出现多余记录")
    return summary, evidence


def main():
    from genomic import genomic
    out = Path("06b")
    if out.exists():
        raise FileExistsError(out)
    libraries = indexed(INPUT/"libraries.tsv", "library")
    windows = indexed(INPUT/"id_map.tsv", "mirscore_id")
    pairs = indexed("../05/05b/duplex.tsv", "duplex_id")
    sequences = indexed("../05/05b/sequences.tsv", "sequence_id")
    if not windows or not libraries or "Run Completed!" not in Path("06a/score.log").read_text():
        raise ValueError("请先确认 06a 完整结束")
    summary, evidence = processing(windows, libraries, pairs, sequences)
    print("官方窗口结果", Counter(r["result"] for r in summary), "文库行", len(evidence))
    local = genomic(pairs, libraries)
    out.mkdir()
    write(out/"windows.tsv", summary)
    write(out/"libraries.tsv", evidence)
    write(out/"genomic.tsv", local)
    print("06b 结束。查看 windows.tsv、libraries.tsv 和 genomic.tsv。")


if __name__ == "__main__":
    main()
