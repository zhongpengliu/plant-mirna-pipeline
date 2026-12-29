"""06c 先在相同双臂内选一个窗口，再判断同一位点的边界，最后分级。"""
from collections import Counter, defaultdict
from pathlib import Path

from homology import annotate
from processing import SIDES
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


def resolve(rows):
    # P1 可跨相邻边界共享。只有同一窗口、同库双臂全长证据复现才可区分。
    passed = [r for r in rows if r["result"] == "Pass"]
    if not passed:
        return ("not_scored" if all(r["result"] == "NOT_SCORED" for r in rows) else "none_pass"), ""
    if len(rows) == 1:
        return "single", passed[0]["duplex_id"]
    if any(r["result"] == "NOT_SCORED" for r in rows):
        return "incomplete", ""
    if len(passed) == 1:
        return "one_pass", passed[0]["duplex_id"]
    repeat = [r for r in passed if r["exact_n"] >= (4 if r["long_review"] else 2)]
    if len(repeat) == 1:
        return "one_replicated", repeat[0]["duplex_id"]
    if not repeat:
        return "unresolved", ""
    end = "_start" if rows[0]["strand"] == "+" else "_end"
    if any(len({r[s+end] for r in repeat}) > 1 for s in SIDES):
        return "multiple_5prime", ""
    return "multiple_3prime", ""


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
    if r["preferred"] != r["duplex_id"] or r["conflict_id"]:
        reasons.append("boundary_not_resolved")
    if r["5p_nc"] or r["3p_nc"]:
        reasons.append("other_ncRNA")
    return ("Tier2", ",".join(reasons)) if reasons else ("Tier1", "replicated_local_pair")


def call_locus(rows, conflict=""):
    status, preferred = resolve(rows)
    for r in rows:
        r.update(boundary=status, preferred=preferred, conflict_id=conflict)
        r["tier"], r["reasons"] = grade(r)
    return dict(locus_id=rows[0]["locus_id"], chrom=rows[0]["chrom"], strand=rows[0]["strand"],
                pairs=len(rows), pass_pairs=sum(r["result"] == "Pass" for r in rows),
                duplexes=",".join(r["duplex_id"] for r in rows), boundary=status, preferred=preferred,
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
    for key, rows in local.items():
        if any(r[c] != pairs[key][c] for r in rows for c in ("locus_id", "chrom", "strand")):
            raise ValueError((key, "06b 定位证据与 05b 不符"))
    by_pair = grouped(windows.values(), "duplex_id")
    skipped = {r["duplex_id"] for r in table("../05/05c/not_exported.tsv")}
    if set(by_pair) | skipped != pairs.keys():
        raise ValueError("有候选尚未核对")
    homology = annotate(seqs)
    result = [summarize_pair(d, by_pair[key], evidence, local[key], seqs, homology)
              for key, d in pairs.items()]
    by_locus = grouped(result, "locus_id")
    if by_locus.keys() != loci.keys():
        raise ValueError("05b 位点表不一致")
    summary = [call_locus(by_locus[key], r["conflict_id"]) for key, r in loci.items()]
    out.mkdir()
    fields = list(result[0])
    write(out/"duplex.tsv", result)
    write(out/"loci.tsv", summary)
    write(out/"homology.tsv", list(homology.values()))
    write(out/"boundaries.tsv", [r for r in result if len(by_locus[r["locus_id"]]) > 1], fields)
    write(out/"te24.tsv", [r for r in result if r["te24"]], fields)
    print("双臂", len(result), Counter(r["tier"] for r in result))
    print("位点", len(summary), Counter(r["tier"] for r in summary))
    print("06c 结束。请看 duplex.tsv、loci.tsv、boundaries.tsv 和 te24.tsv。")


if __name__ == "__main__":
    main()
