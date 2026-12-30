"""06c 先为每套双臂选择代表窗口，再按 05b 的直接相邻关系裁决并分级。"""
from collections import Counter, defaultdict
from pathlib import Path

from boundaries import decision, neighborhoods
from homology import annotate
from processing import SIDES, qualifies
from tables import indexed, table, write


def grouped(rows, key):
    out = defaultdict(list)
    for row in rows:
        out[row[key]].append(row)
    return out


def choose(windows):
    # 同一 D 不跨窗口汇总文库。最后的编号只为排序稳定，不是证据。
    def rank(w):
        p = float(w["median_p1"]) if w["median_p1"] != "NA" else -1
        return w["result"] != "Pass", -int(w["strict_n"]), -p, w["mirscore_id"]
    return min(windows, key=rank)


def dominant(rows):
    # 每个严格合格、两臂都有全长 reads 的生物学文库最多贡献一次，平局不投票。
    wins = Counter()
    for r in rows:
        a, b = int(r["exact_5p"]), int(r["exact_3p"])
        if a != b:
            wins["5p" if a > b else "3p"] += 1
    arm = ""
    if wins["5p"] != wins["3p"]:
        arm = "5p" if wins["5p"] > wins["3p"] else "3p"
    return arm, wins


def te_class(d):
    if any(d[a+"_TE_nt"] == "NA" for a in SIDES):
        return "not_assessed"
    if all(int(d[a+"_TE_nt"]) == len(d[a+"_seq"]) for a in SIDES):
        return "both_full"
    return "overlap" if any(int(d[a+"_TE_nt"]) for a in SIDES) else "none"


def anchored(d, seqs, row):
    # XW 分配给该位点不等于唯一定位。要求至少一臂全基因组精确位置数也为 1。
    return any(seqs[d[s+"_id"]]["genome_loci"] == "1" and int(row["unique_"+s]) > 0
               for s in SIDES)


def summarize_pair(d, windows, by_window, local, seqs, homology):
    w = choose(windows) if windows else {}
    passed = sum(r["result"] == "Pass" for r in windows)
    exact = [r for r in by_window[w.get("mirscore_id")] if r["strict"] == r["exact_both"] == "1"]
    samples = {r["sample"] for r in exact}
    arm, wins = dominant(exact)
    length = len(d[arm+"_seq"]) if arm else ""
    # 同库的全基因组定位必须与代表窗口相交，不能拼接不同样本的证据。
    placed = [r for r in local if r["sample"] in samples and r["strict"] == r["exact_both"] == "1"]
    located = [r for r in placed if anchored(d, seqs, r) and int(r["all_reads"]) > int(r["opposite"])]
    lengths = [len(d[s+"_seq"]) for s in SIDES]
    te = te_class(d)
    long = length in (23, 24) or (not arm and all(n in (23, 24) for n in lengths))
    stable = bool(arm and wins[arm] >= (4 if long else 2))
    return dict(**d, submitted=len(windows), passed=passed, result=w.get("result", "NOT_SCORED"),
                representative=w.get("mirscore_id", ""), window_length=w.get("length", ""),
                window_sensitive=int(0 < passed < len(windows)), flags=w.get("flags", ""),
                official_arm=w.get("official_arm", ""), official_n=w.get("official_n", 0),
                strict_n=int(w.get("strict_n", 0)), exact_n=len(exact), exact_samples=w.get("exact_samples", ""),
                median_p0=w.get("median_p0", "NA"), median_p1=w.get("median_p1", "NA"),
                wins_5p=wins["5p"], wins_3p=wins["3p"], dominant=arm, dominant_nt=length,
                stable=int(stable), long_review=int(long),
                guide_seq=d[arm+"_seq"] if arm else "", guide_id=d[arm+"_id"] if arm else "",
                guide_homology=homology[d[arm+"_id"]]["homology"] if arm else "",
                loci_5p=seqs[d["5p_id"]]["genome_loci"], loci_3p=seqs[d["3p_id"]]["genome_loci"],
                placed_n=len(placed), anchored_n=len(located),
                anchored_samples=",".join(r["sample"] for r in located),
                local_5p=sum(int(r["exact_5p"]) for r in local),
                local_3p=sum(int(r["exact_3p"]) for r in local),
                start_5p=sum(int(r["start_5p"]) for r in local),
                start_3p=sum(int(r["start_3p"]) for r in local),
                shared=sum(int(r["near_shared"]) for r in local),
                exclusive=sum(int(r["near_exclusive"]) for r in local),
                sense=sum(int(r["all_reads"]) for r in local),
                opposite=sum(int(r["opposite"]) for r in local),
                te=te, has24=int(24 in lengths), te24=int(te == "both_full" and 24 in lengths))


def check_window(w, rows, d):
    """只校验 06b 交接，不重新选择或合并文库。"""
    name = w["mirscore_id"]
    if w["result"] not in ("Pass", "Fail") or any(
            w[k] != d[k] for k in ("chrom", "strand", "locus_id", "5p_id", "3p_id")):
        raise ValueError((name, "评分状态或双臂归属错误"))
    strict, exact = set(), set()
    for r in rows:
        a, b, x, y, total = (int(r[k]) for k in ("near_5p", "near_3p", "exact_5p", "exact_3p", "all_reads"))
        good = qualifies(a, b, total)
        if (not (0 <= x <= a and 0 <= y <= b and a+b <= total)
                or r["strict"] != str(int(good)) or r["exact_both"] != str(int(x > 0 and y > 0))):
            raise ValueError((name, r["sample"], "06b 加工判定与读数不符"))
        if good:
            strict.add(r["sample"])
            if x and y:
                exact.add(r["sample"])
    for field, samples in (("strict", strict), ("exact", exact)):
        listed = w[field+"_samples"].split(",") if w[field+"_samples"] else []
        if len(samples) != int(w[field+"_n"]) or samples != set(listed) or len(listed) != len(samples):
            raise ValueError((name, field, "06b 复现库数或样本名不符"))


def grade(r):
    """证据等级是本流程的保守规则，和官方 Pass / Fail 分列。"""
    if r["result"] == "NOT_SCORED":
        return "NOT_SCORED", "not_exported"
    if r["result"] == "Fail":
        return "Tier3", "no_pass"
    n = 4 if r["long_review"] else 2
    reasons = []
    if r["strict_n"] < n:
        reasons.append("low_replication")
    if r["exact_n"] < n:
        reasons.append("exact_pair_limited")
    if not r["stable"]:
        reasons.append("arm_uncertain")
    if r["long_review"]:
        reasons.append("long_product_requires_independent_evidence")
    elif r["dominant"] and r["dominant_nt"] not in (20, 21, 22):
        reasons.append("noncanonical_length")
    if int(r["window_length"]) > 300:
        reasons.append("long_precursor")
    if r["window_sensitive"]:
        reasons.append("window_sensitive")
    if r["anchored_n"] < n:
        reasons.append("local_support_limited" if r["placed_n"] < n else "unique_or_strand_limited")
    # 05b 的冲突编号只保留来源。唯一通过但复现不足已在 exact_pair_limited 记录。
    if r["preferred"] != r["duplex_id"] and r["boundary"] != "insufficient_replication":
        reasons.append("boundary_not_resolved")
    if r["5p_nc"] or r["3p_nc"]:
        reasons.append("other_ncRNA")
    return ("Tier2", ",".join(reasons)) if reasons else ("Tier1", "replicated_local_pair")


def call_locus(rows, conflict, neighbors, by_id):
    call = decision(rows, neighbors, by_id)
    for r in rows:
        r.update(**call, conflict_id=conflict)
        r["tier"], r["reasons"] = grade(r)
    return dict(locus_id=rows[0]["locus_id"], chrom=rows[0]["chrom"], strand=rows[0]["strand"],
                pairs=len(rows), pass_pairs=sum(r["result"] == "Pass" for r in rows),
                duplexes=",".join(sorted(r["duplex_id"] for r in rows)), **call,
                tier=min((r["tier"] for r in rows), key=("Tier1","Tier2","Tier3","NOT_SCORED").index),
                conflict_id=conflict)


def main():
    out = Path("06c")
    if out.exists():
        raise FileExistsError(out)
    seqs = indexed("../05/05b/sequences.tsv", "sequence_id")
    pairs = indexed("../05/05b/duplex.tsv", "duplex_id")
    loci = indexed("../05/05b/loci.tsv", "locus_id")
    windows = indexed("06b/windows.tsv", "mirscore_id")
    evidence = grouped(table("06b/libraries.tsv"), "mirscore_id")
    local = grouped(table("06b/genomic.tsv"), "duplex_id")
    samples = indexed("06a/inputs/libraries.tsv", "sample")
    submitted = indexed("06a/inputs/id_map.tsv", "mirscore_id")
    if (not samples or not windows or windows.keys() != submitted.keys() or
            any(windows[k][col] != value for k, row in submitted.items() for col, value in row.items())):
        raise ValueError("06b 窗口与 06a 提交记录不符")
    for expected, data in ((windows, evidence), (pairs, local)):
        if expected.keys() != data.keys() or any(len(rows) != len(samples) or
              {r["sample"] for r in rows} != samples.keys() for rows in data.values()):
            raise ValueError("06b 的逐库数据不完整")
    for key, rows in evidence.items():
        for r in rows:
            if (r["group"] != samples[r["sample"]]["group"] or
                    any(r[c] != windows[key][c] for c in ("duplex_id", "locus_id"))):
                raise ValueError((key, r["sample"], "06b 文库分组或窗口归属错误"))
        check_window(windows[key], rows, pairs[windows[key]["duplex_id"]])
    for key, rows in local.items():
        if any(r[c] != pairs[key][c] for r in rows for c in ("locus_id", "chrom", "strand")):
            raise ValueError((key, "06b 定位证据与 05b 不符"))
    by_pair = grouped(windows.values(), "duplex_id")
    skipped = set()
    for r in table("../05/05c/not_exported.tsv"):
        key = r["duplex_id"]
        if not r["reason"] or any(r[c] != pairs[key][c] for c in ("locus_id", "chrom", "strand")):
            raise ValueError((key, "未导出记录与 05b 不符"))
        skipped.add(key)
    if set(by_pair) | skipped != pairs.keys():
        raise ValueError("有候选尚未核对")
    neighbors = neighborhoods(pairs, loci, "../05/05b/relations.tsv")
    homology = annotate(seqs)
    result = [summarize_pair(d, by_pair[key], evidence, local[key], seqs, homology)
              for key, d in pairs.items()]
    by_locus = grouped(result, "locus_id")
    by_id = {r["duplex_id"]: r for r in result}
    summary = [call_locus(by_locus[key], r["conflict_id"], neighbors, by_id) for key, r in loci.items()]
    out.mkdir()
    fields = list(result[0])
    write(out/"duplex.tsv", result)
    write(out/"loci.tsv", summary)
    write(out/"homology.tsv", list(homology.values()))
    adjacent = [r for r in result if r["candidate_count"] > 1]
    write(out/"boundaries.tsv", adjacent, fields)
    write(out/"te24.tsv", [r for r in result if r["te24"]], fields)
    print("双臂", len(result), Counter(r["tier"] for r in result))
    print("位点", len(summary), Counter(r["tier"] for r in summary))
    print("有直接邻居的双臂", len(adjacent), "链式冲突组", len({r["conflict_id"] for r in adjacent if r["conflict_id"]}))
    print("06c 结束。请看 duplex.tsv、loci.tsv、boundaries.tsv 和 te24.tsv。")


if __name__ == "__main__":
    main()
