"""05b 位点归组，保留不同的双臂和共享序列。只标记来源，不删候选。"""
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from pathlib import Path

from records import DISCOVERY, REFERENCE, PAIR_FIELDS, join, members, pre_bounds, table, te_path, write
from grouping import differences, partition


def te_bases(pairs, path):
    """只关心候选臂的碱基。对重叠 TE 求并集，不用全基因组逐碱基分配内存。"""
    if not path.is_file():
        if path.is_symlink():
            raise FileNotFoundError(path)
        return None
    sites = defaultdict(set)
    for p in pairs:
        for x in (p.p5, p.p3):
            sites[p.chrom].update(range(x.start, x.end+1))
    positions = {c: sorted(s) for c, s in sites.items()}
    covered = defaultdict(set)
    with path.open() as lines:
        for line in lines:
            if line.startswith("#") or not line.strip():
                continue
            chrom, _, _, a, b, _ = line.split("\t", 5)
            if chrom in positions:
                loc = positions[chrom]
                i, j = bisect_left(loc, int(a)), bisect_right(loc, int(b))
                if i < j:
                    covered[chrom].update(loc[i:j])
    return covered


def sequence_rows(groups, lids, dids, samples):
    use = defaultdict(list)
    for p in groups:
        use[p.p5.seq].append((p, "5p", p.p5))
        use[p.p3.seq].append((p, "3p", p.p3))
    fields = "clean_total detected_libraries mature_id star_id genome_loci nc_types".split()
    lookup = {}
    prediction = {arm.seq for p,rows in groups.items() if any(r["tool"] for r in rows)
                  for arm in (p.p5,p.p3)}
    for r in table(DISCOVERY/"evidence/sequence_reads.tsv"):
        seq = r["sequence"]
        if seq in prediction:
            if seq in lookup:
                raise ValueError(("预测证据序列重复",seq))
            lookup[seq] = r
    if lookup.keys()!=prediction:
        raise ValueError("04 四软件的表达证据缺失")
    panel = Path("05a/reference.tsv")
    enabled = any("source_type" in row for rows in groups.values() for row in rows)
    if enabled != (panel.exists() or panel.is_symlink()):
        raise ValueError("05a 参考表与来源表不配套")
    if enabled:
        seen = set()
        for r in table(panel):
            seq = r["sequence"]
            if seq in seen or (seq in lookup and any(lookup[seq][k]!=r[k] for k in fields+samples)):
                raise ValueError(("参考重复或与四软件计数不一致",seq))
            seen.add(seq)
            if seq in use:
                lookup[seq] = r
    if lookup.keys()!=use.keys():
        raise ValueError("缺少双臂计数证据")
    result, ids, detected = [], {}, {}
    for n, seq in enumerate(sorted(use), 1):
        ids[seq] = f"S{n:05d}"
        ev = lookup[seq]
        detected[seq] = {s for s in samples if int(ev[s]) > 0}
        if (sum(int(ev[s]) for s in samples) != int(ev["clean_total"])
                or len(detected[seq]) != int(ev["detected_libraries"])):
            raise ValueError(("逐库 reads 与总数不符", seq))
        loci, sites, precursors, primary, named = set(), set(), set(), set(), set()
        primary_sites, named_sites = set(), set()
        for p, side, a in use[seq]:
            loci.add(lids[p])
            site = (p.chrom, p.strand, a.start, a.end)
            sites.add(site)
            for r in groups[p]:
                precursors.add((p.chrom, p.strand, *pre_bounds(r)))
                if r["primary_arm"] == side:
                    primary.add(lids[p])
                    primary_sites.add(site)
                    # miRador 常将两条臂互列为主臂。另列其余工具明确标出的主臂位点。
                    if r["tool"] != "miRador":
                        named.add(lids[p])
                        named_sites.add(site)
        result.append([ids[seq], seq, len(seq), len(loci), len(sites), len(precursors),
                       len(primary), len(named), len(primary_sites), len(named_sites),
                       join(loci), join(primary), join(named),
                       join(dids[p] for p, _, _ in use[seq]), *[ev[k] for k in fields+samples]])
    header = ("sequence_id sequence length locus_count arm_site_count precursor_count "
              "primary_locus_count named_locus_count primary_site_count named_site_count "
              "loci primary_loci named_loci duplexes")
    return ids, lookup, detected, header.split()+fields+samples, result


def main():
    out = Path("05b")
    if out.exists():
        raise FileExistsError(out)
    groups = members()
    dids = {p: rows[0]["duplex_id"] for p, rows in groups.items()}
    pres = {p: {pre_bounds(r) for r in rows} for p, rows in groups.items()}
    # 同一精确组合的所有前体均含两臂，故其原始区间并集连续。
    spans = {p: (min(a for a,b in ends), max(b for a,b in ends)) for p, ends in pres.items()}
    blocks, conflicts, links = partition(spans)
    tools = {p: {r["tool"] for r in rows if r["tool"]} for p, rows in groups.items()}
    ref = {p: join(r["original_id"] for r in rows if not r["tool"]) for p,rows in groups.items()}
    with_ref = any("source_type" in row for rows in groups.values() for row in rows)
    loci, lids, support = [], {}, {}
    for n, block in enumerate(blocks, 1):
        key = f"L{n:05d}"
        support[key] = set.union(*(tools[p] for p in block))
        for p in block:
            lids[p] = key
        loci.append([key, *block[0][:2], min(spans[p][0] for p in block), max(spans[p][1] for p in block),
                     len(block), join(dids[p] for p in block), len(set.union(*(pres[p] for p in block))),
                     len(support[key]), join(support[key]), conflicts.get(block[0], "")])

    samples = [r["sample"] for r in table(DISCOVERY/"predictions/all/libraries.tsv")]
    ids, reads, detected, header, sequences = sequence_rows(groups, lids, dids, samples)
    path = te_path(REFERENCE)
    covered = te_bases(groups, path) if path else None
    duplexes = []
    for p in sorted(groups):
        def coverage(a):
            if covered is None:
                return "NA"
            return sum(i in covered[p.chrom] for i in range(a.start, a.end+1))
        x, y = p.p5.seq, p.p3.seq
        both = detected[x] & detected[y]
        duplexes.append([dids[p], lids[p], *p.fields(), ids[x], ids[y], len(tools[p]), join(tools[p]),
                         len(support[lids[p]]), join(support[lids[p]]), len(pres[p]), len(groups[p]),
                         reads[x]["clean_total"], reads[y]["clean_total"], len(both), join(both),
                         coverage(p.p5), coverage(p.p3), reads[x]["nc_types"], reads[y]["nc_types"]])
        if with_ref:
            origin = "both" if ref[p] and tools[p] else ("reference" if ref[p] else "prediction")
            duplexes[-1].extend([origin,ref[p]])
    relations = [[dids[a], dids[b], lids[a], lids[b], kind, *differences(a,b),
                  int(lids[a] == lids[b]), conflicts.get(a, "") if kind == "within_1nt" else ""]
                 for a,b,kind in links]
    out.mkdir()
    write(out/"loci.tsv", "locus_id chrom strand pre_min pre_max duplex_count duplexes precursor_count "
          "locus_tool_count locus_tools conflict_id", loci)
    write(out/"duplex.tsv", "duplex_id locus_id "+PAIR_FIELDS+
          " 5p_id 3p_id duplex_tool_count duplex_tools locus_tool_count locus_tools precursor_count "
          "source_count 5p_reads 3p_reads co_libraries co_samples 5p_TE_nt 3p_TE_nt 5p_nc 3p_nc"+
          (" origin reference_models" if with_ref else ""),duplexes)
    write(out/"sequences.tsv", header, sequences)
    write(out/"relations.tsv", "duplex_a duplex_b locus_a locus_b relation shift_5p_5end "
          "shift_5p_3end shift_3p_5end shift_3p_3end same_locus conflict_id", relations)
    print("位点", len(blocks), "双臂", len(dids), "单臂序列", len(ids), "连锁冲突组", len(set(conflicts.values())))
    print("每个位点的双臂数", dict(Counter(map(len, blocks))), "相邻关系", dict(Counter(r[4] for r in relations)))
    print("位点工具支持数", dict(Counter(map(len, support.values()))),
          "单工具双臂中位点多工具", sum(len(tools[p]) == 1 < len(support[lids[p]]) for p in groups))


if __name__ == "__main__":
    main()
