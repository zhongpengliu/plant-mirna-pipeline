"""可选对照。输入同组装旧版 05 的 results_v3，历史记录不参与当前候选整合。"""
import argparse
from collections import defaultdict
from pathlib import Path

from grouping import partition
from records import DISCOVERY, PAIR_FIELDS, join, members, pair, pre_bounds, table, write
from sources import fasta
from windows import window


def status(old, new):
    if old and new:
        return "shared"
    return "legacy_only" if old else "current_only"


def summary(label, old, new):
    a, b = set(old), set(new)
    return [label, len(a), len(b), len(a & b), len(a-b), len(b-a)]


def regroup(pres):
    spans = {p: (min(a for a,b in ends), max(b for a,b in ends)) for p,ends in pres.items()}
    blocks, conflicts, _ = partition(spans)
    return blocks, conflicts


def read_old(root):
    labels = {r["source_id"]:r["locus_id"] for r in table(root/"03_locus_members.tsv")}
    old, pres, tools = {}, defaultdict(set), defaultdict(set)
    for r in table(root/"02_verified.tsv"):
        if r["verify_status"] != "VERIFIED":
            continue
        p = pair(r, "arm1", "arm2")
        lid = labels[r["source_id"]]
        if old.setdefault(p,lid) != lid:
            raise ValueError(("同一精确组合对应多个旧分组",p))
        pres[p].add((int(r["start"]), int(r["end"])))
        tools[p].add(r["tool"])
    check = {pair(r,"left","right"): set(r["legacy"].split(","))
             for r in table(DISCOVERY/"comparison/duplex.tsv") if r["legacy"]}
    if tools != check:
        raise ValueError("历史 05 的双臂及软件与 04 的 legacy 列不匹配")
    inputs = defaultdict(list)
    for r in table(root/"mirscore_input/id_map.tsv"):
        p = pair(r, "arm1", "arm2")
        a, b = int(r["submitted_start"]), int(r["submitted_end"])
        if (a,b) != window(p,(int(r["source_start"]), int(r["source_end"]))):
            raise ValueError("旧版侧翼规则不同，请勿直接对照")
        inputs[p,a,b,r["submitted_seq"]].append(r["mirscore_id"])
    return old, pres, tools, inputs


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("results_v3", type=Path)
    root = cli.parse_args().results_v3
    out = Path("comparison")
    if out.exists():
        raise FileExistsError(out)
    old, pre, tools, old_files = read_old(root)
    current = {pair(r):r for r in table("05b/duplex.tsv")}
    by_id = {r["duplex_id"]:p for p,r in current.items()}
    hairpins = fasta(Path("05c/hairpin.fa"))
    new_files = {}
    for r in table("05c/id_map.tsv"):
        p, name = by_id[r["duplex_id"]], r["mirscore_id"]
        key = (p, int(r["submitted_start"]), int(r["submitted_end"]), hairpins[name])
        if key in new_files:
            raise ValueError(("重复评分输入", key))
        new_files[key] = name

    # 分开复算历史位点。跨版比较仅作映射，不能给任一版本增加支持。
    old_blocks, _ = regroup(pre)
    original = defaultdict(set)
    for p,lid in old.items():
        original[lid].add(p)
    reproduced = set(old_blocks) == {tuple(sorted(g)) for g in original.values()}
    for p, rows in members().items():
        pre[p].update(pre_bounds(r) for r in rows)
    blocks, conflicts = regroup(pre)
    loci, duplexes = [], []
    exact_anchors = 0
    old_blocks_seen, new_blocks_seen = set(), set()
    for i, block in enumerate(blocks, 1):
        key = f"B{i:05d}"
        x, y = set(block) & old.keys(), set(block) & current.keys()
        l1, l2 = {old[p] for p in x}, {current[p]["locus_id"] for p in y}
        if len(l1)>1 or len(l2)>1 or any(p in conflicts for p in block):
            raise ValueError(("跨版本位点对应不唯一，需分开核对", block))
        kind = status(x,y)
        if x:
            old_blocks_seen.add(key)
        if y:
            new_blocks_seen.add(key)
        if x & y:
            exact_anchors += 1
        if x and y:
            kind = "same_pairs" if x == y else ("partial" if x & y else "boundary_only")
        loci.append([key, *block[0][:2], min(p.bounds()[0] for p in block), max(p.bounds()[1] for p in block),
                     join(l1), join(l2), kind, len(x),len(y),len(x & y),
                     join(t for p in x for t in tools[p]), join(current[p]["duplex_id"] for p in y),
                     join(t for p in y for t in current[p]["duplex_tools"].split(","))])
        for p in block:
            cur = current.get(p,{})
            ltools, rtools = join(tools.get(p,[])), cur.get("duplex_tools","")
            state = status(ltools,rtools)
            if state == "shared" and ltools != rtools:
                state = "support_changed"
            duplexes.append([key, old.get(p,""),cur.get("locus_id",""),cur.get("duplex_id",""),
                             *p.fields(),ltools,rtools,state])

    windows = []
    for k in sorted(old_files.keys() | new_files.keys()):
        p,a,b,_ = k
        left,right = join(old_files.get(k,[])), new_files.get(k,"")
        windows.append([*p.fields(),a,b,left,right,status(left,right)])
    def seqs(keys):
        return {arm.seq for p in keys for arm in (p.p5,p.p3)}
    s1, s2 = seqs(old), seqs(current)
    seq_ids = {r["sequence"]:r["sequence_id"] for r in table("05b/sequences.tsv")}
    n_old, n_new = len(old_blocks_seen), len(new_blocks_seen)
    if n_old != len(old_blocks) or n_new != len({r["locus_id"] for r in current.values()}):
        raise ValueError("跨版归组导致一对多，不能做一对一位点比较")
    counts = [summary("exact_duplex",old,current),
              ["locus_by_exact_anchor",n_old,n_new,exact_anchors,n_old-exact_anchors,n_new-exact_anchors],
              summary("locus_within_1nt",old_blocks_seen,new_blocks_seen),
              summary("arm_sequence",s1,s2),summary("scoring_input",old_files,new_files)]
    out.mkdir()
    write(out/"counts.tsv","unit legacy current shared legacy_only current_only",counts)
    write(out/"loci.tsv","block chrom strand arm_min arm_max legacy_locus locus_id status "
          "legacy_pairs current_pairs shared_pairs legacy_tools duplexes current_tools",loci)
    write(out/"duplex.tsv","block legacy_locus locus_id duplex_id "+PAIR_FIELDS+
          " legacy_tools current_tools status",duplexes)
    write(out/"sequences.tsv","sequence sequence_id status",
          ([s,seq_ids.get(s,""),status(s in s1,s in s2)] for s in sorted(s1|s2)))
    write(out/"windows.tsv",PAIR_FIELDS+" submitted_start submitted_end legacy_ids mirscore_id status",windows)
    print("历史位点数",len(original),"同规则重分组",len(old_blocks),"成员完全相同",reproduced)
    print("旧输入去重前",sum(map(len,old_files.values())),"去重后",len(old_files))
    for row in counts:
        print(*row)


if __name__ == "__main__":
    main()
