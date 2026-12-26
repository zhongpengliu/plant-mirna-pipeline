"""09c 各软件原始比对 → 预测切割键 → 每条成熟序列与基因的最强单个位点。"""
from collections import Counter, defaultdict
from pathlib import Path
from tables import rows, save, indexed, fasta, joined
from formats import read_targetfinder, read_psrobot, read_srnaminer
from anchors import normalize

TOOLS = {"TargetFinder": (read_targetfinder, "09b_targetfinder/targets.raw.tsv"),
         "psRobot": (read_psrobot, "09b_psrobot/targets.raw.gTP"),
         "sRNAminer": (read_srnaminer, "09b_srnaminer/targets.raw.tsv")}
HITS = ("tool source_line sequence_id grade transcript_id gene_id raw_start raw_end raw_score "
        "target_start target_end mature_start mature_end mature_sequence mirna_aln_3to5 "
        "target_aln_5to3 eligible issue center projected_10 anchor genomic_bond")
SITES = ("sequence_id grade transcript_id gene_id tier anchor genomic_bond projected_10 center "
         "n_tools tools intervals n_raw TargetFinder_scores psRobot_scores sRNAminer_scores "
         "adjacent_1nt tx_guides bond_guides other_tx_guides other_bond_guides noncanonical_others")
PAIRS = ("sequence_id grade gene_id tier n_sites n_transcripts n_bonds top_n_tools top_sites "
         "top_bonds top_shared any_shared all_top_shared other_guides")


def predictions(queries):
    tx = indexed(rows("09a/transcripts.tsv"), "tool_id")
    refs = dict(fasta("09a/transcripts.fa"))
    if refs.keys() != tx.keys() or any(len(refs[k]) != int(v["length"]) for k, v in tx.items()):
        raise ValueError("转录本及编号表不符")
    if dict(fasta("09a/mature.fa")) != {k: v["sequence"] for k, v in queries.items()}:
        raise ValueError("成熟序列及编号表不符")
    for tool, (reader, path) in TOOLS.items():
        if tool == "TargetFinder":
            # 零命中也应有 No results for 记录，必须覆盖每条查询。
            with open(path) as f:
                seen = {line.split("\t")[0].removeprefix("No results for ").strip()
                        for line in f if line.strip()}
            if seen != queries.keys():
                raise ValueError(f"TargetFinder 查询不全或未知编号 {seen ^ queries.keys()}")
        for hit in reader(path):
            name = hit["target_id"]
            yield normalize(hit, queries[hit["query_id"]], tx[name], refs[name])


def group_by(items, keys):
    groups = defaultdict(list)
    for r in items:
        groups[tuple(r[k] for k in keys.split())].append(r)
    return groups


def merge_sites(hits):
    groups = defaultdict(list)
    tx_guides, bond_guides, weak = defaultdict(set), defaultdict(set), defaultdict(set)
    positions = defaultdict(set)
    for h in hits:
        if h["eligible"] != "YES":
            continue
        guide, tx, pos, key = h["sequence_id"], h["transcript_id"], h["anchor"], h["genomic_bond"]
        if pos:
            tx_guides[tx, pos].add(guide)
            bond_guides[key].add(guide)
            positions[guide, tx].add(pos)
        elif key:
            weak[key].add(guide)
        # 完全相同的第 10 位投影合票。无可靠中心时保留区间，不能提升为 T1/T2。
        site = (pos, 0, 0) if pos else (0, h["target_start"], h["target_end"])
        groups[guide, tx, site].append(h)
    for (guide, tx, _), group in sorted(groups.items()):
        h = group[0]
        pos = h["anchor"]
        keys = {r["genomic_bond"] for r in group}
        key = keys.pop() if len(keys) == 1 else ""
        tools = {r["tool"] for r in group}
        tier = ("T1" if len(tools) >= 2 else "T2") if pos else "T3"
        tx_set = tx_guides[tx, pos] if pos else set()
        bond_set = bond_guides[key] if pos else set()
        neighbors = {pos-1, pos+1} & positions[guide, tx] if pos else set()
        scores = {t + "_scores": joined(r["raw_score"] for r in group if r["tool"] == t) for t in TOOLS}
        yield dict(sequence_id=guide, grade=h["grade"], transcript_id=tx, gene_id=h["gene_id"],
                   tier=tier, anchor=pos, genomic_bond=key,
                   projected_10=joined(str(r["projected_10"]) for r in group if r["projected_10"]),
                   center=joined(r["center"] for r in group), n_tools=len(tools), tools=joined(tools),
                   intervals=joined(f"{r['target_start']}-{r['target_end']}" for r in group),
                   n_raw=len(group), **scores, adjacent_1nt=joined(map(str, neighbors)),
                   tx_guides=len(tx_set), bond_guides=len(bond_set),
                   other_tx_guides=joined(tx_set - {guide}), other_bond_guides=joined(bond_set - {guide}),
                   noncanonical_others=joined(weak[key] - {guide}) if pos else "")


def merge_pairs(sites):
    for (guide, gene), group in sorted(group_by(sites, "sequence_id gene_id").items()):
        tier = min(s["tier"] for s in group)
        n = max(s["n_tools"] for s in group if s["tier"] == tier)
        top = [s for s in group if s["tier"] == tier and s["n_tools"] == n]
        # 排名相同的不同位点全部列出，不跨转录本累加工具票数。
        yield dict(sequence_id=guide, grade=top[0]["grade"], gene_id=gene, tier=tier,
                   n_sites=len(group), n_transcripts=len({s["transcript_id"] for s in group}),
                   n_bonds=len({s["genomic_bond"] for s in group if s["anchor"]}),
                   top_n_tools=n, top_sites=joined(s["transcript_id"] + "@" + (str(s["anchor"])
                                                 or "interval=" + s["intervals"]) for s in top),
                   top_bonds=joined(s["genomic_bond"] for s in top if s["anchor"]),
                   top_shared=int(any(s["bond_guides"] > 1 for s in top)),
                   any_shared=int(any(s["bond_guides"] > 1 for s in group)),
                   all_top_shared=int(all(s["bond_guides"] > 1 for s in top)),
                   other_guides=joined(g for s in group for g in s["other_bond_guides"].split(";") if g))


def shared_bonds(sites, guides):
    for (key,), group in sorted(group_by((s for s in sites if s["bond_guides"] > 1), "genomic_bond").items()):
        seqs = sorted({r["sequence_id"] for r in group})
        counts = Counter(r["sequence_id"] for r in group if r["tier"] == "T1")
        yield dict(genomic_bond=key, genes=joined(s["gene_id"] for s in group),
                   n_guides=len(seqs), n_T1_guides=len(counts), guides=joined(seqs),
                   S1=joined(q for q in seqs if guides[q]["grade"] == "S1"),
                   S2=joined(q for q in seqs if guides[q]["grade"] == "S2"),
                   low=joined(q for q in seqs if guides[q]["scope"] == "LOW"),
                   same_tx=int(any(r["tx_guides"] > 1 for r in group)),
                   positions=joined(s["transcript_id"] + "@" + str(s["anchor"]) for s in group))


def main():
    out = Path("09c")
    out.mkdir()
    q = indexed(rows("09a/mirnas.tsv"), "tool_id")
    guides = indexed(q.values(), "sequence_id")
    hits = list(predictions(q))
    save(out / "predictions.tsv", HITS, hits)
    save(out / "unresolved.tsv", HITS, (h for h in hits if h["eligible"] == "NO"))
    sites = list(merge_sites(hits))
    pairs = list(merge_pairs(sites))
    shared = list(shared_bonds(sites, guides))
    save(out / "sites.tsv", SITES, sites)
    save(out / "pairs.tsv", PAIRS, pairs)
    save(out / "shared.tsv", "genomic_bond genes n_guides n_T1_guides guides S1 S2 low same_tx positions", shared)
    if sum(r["n_raw"] for r in sites) != sum(h["eligible"] == "YES" for h in hits):
        raise ValueError("软件命中与位点不平")
    counts = Counter((p["sequence_id"], p["tier"]) for p in pairs)
    by_tool = Counter((h["sequence_id"], h["tool"]) for h in hits)
    summary = []
    for name, guide in guides.items():
        summary.append(dict(sequence_id=name, grade=guide["grade"], scope=guide["scope"],
                            **{t: by_tool[name, t] for t in TOOLS},
                            **{t: counts[name, t] for t in ("T1", "T2", "T3")}))
    save(out / "guides.tsv", " ".join(summary[0]), summary)
    for data, what, key in [(hits, "predictions", "tool"), (hits, "center", "center"),
                            (sites, "sites", "tier"), (pairs, "pairs", "tier")]:
        print(what, Counter((r["grade"], r[key]) for r in data))
    print("shared bonds", len(shared))


if __name__ == "__main__":
    main()
