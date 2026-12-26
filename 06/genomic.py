"""在同一暂定位点用相同区间检查所有备选边界。独立于前体比对。"""
from collections import Counter, defaultdict
from pathlib import Path

from processing import SIDES, bounds, ends, fraction, metrics


def local_reads(bam, chrom, strand, left, right):
    same, unique = Counter(), Counter()
    opposite = 0
    for read in bam.fetch(chrom, left-1, right):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.get_tag("NM"):
            continue
        pos = read.reference_start+1, read.reference_end
        if pos[0] < left or pos[1] > right:
            continue
        if read.cigarstring != f"{read.query_length}M":
            raise ValueError("只支持 04 ShortStack 的无缺口全长比对")
        weight = read.get_tag("XW")
        if weight < 1:
            continue
        if read.is_reverse != (strand == "-"):
            opposite += weight
        else:
            same[pos] += weight
            if read.get_tag("XX") == 1:
                unique[pos] += weight
    return same, unique, opposite


def support(hits, options, strand):
    # 同一条定位记录可以同时位于多套 ±1 区间，只在各自方案中各计一次。
    n = defaultdict(Counter)
    five = 0 if strand == "+" else 1
    for pos, weight in hits.items():
        matches = []
        for key, arms in options.items():
            for side, arm in arms.items():
                if all(abs(a-b) <= 1 for a, b in zip(pos, arm)):
                    matches.append(key)
                    if pos[five] == arm[five]:
                        n[key]["start_"+side] += weight
        for key in matches:
            n[key]["shared" if len(matches) > 1 else "exclusive"] += weight
    return n


def genomic(pairs, libraries):
    import pysam
    loci = defaultdict(list)
    for d in pairs.values():
        loci[d["locus_id"]].append(d)
    results = []
    for lib in libraries.values():
        sample = lib["sample"]
        path = Path("../04/shortstack/aligned")/sample/(sample+"_trimmed_condensed.bam")
        with pysam.AlignmentFile(path, "rb", require_index=True) as bam:
            for locus, choices in loci.items():
                (chrom, strand), = {(d["chrom"], d["strand"]) for d in choices}
                options = {d["duplex_id"]: {a: bounds(d, a) for a in SIDES} for d in choices}
                # 同一 L 内所有双臂的外缘各加 10 nt。共用分母，不能再将各 D 的读数相加。
                left = max(1, min(a[0] for arms in options.values() for a in arms.values())-10)
                right = min(bam.get_reference_length(chrom),
                            max(a[1] for arms in options.values() for a in arms.values())+10)
                same, unique, opposite = local_reads(bam, chrom, strand, left, right)
                evidence = support(same, options, strand)
                for key, arms in options.items():
                    c = ends(same, arms)
                    e = evidence[key]
                    if e["shared"]+e["exclusive"] != c["near_5p"]+c["near_3p"]:
                        raise ValueError((key, sample, "重叠计数不符"))
                    results.append(dict(duplex_id=key, locus_id=locus, sample=sample, chrom=chrom,
                                        strand=strand, left=left, right=right, **metrics(c),
                                        opposite=opposite, sense_pct=fraction(c["all"], c["all"]+opposite),
                                        unique_5p=unique[arms["5p"]], unique_3p=unique[arms["3p"]],
                                        start_5p=e["start_5p"], start_3p=e["start_3p"],
                                        near_shared=e["shared"], near_exclusive=e["exclusive"]))
    return results
