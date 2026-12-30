"""06c 使用 05b 的直接相邻关系。冲突编号只用于追溯，不能替代逐对比较。"""
import csv
from collections import defaultdict
from pathlib import Path

ENDS = ("5p_start", "5p_end", "3p_start", "3p_end")
SHIFTS = ("shift_5p_5end", "shift_5p_3end", "shift_3p_5end", "shift_3p_3end")


def positions(d):
    # 以转录方向定义两条臂的 5′、3′ 端。负链取反后也按递增顺序比较。
    a, b, c, e = (int(d[k]) for k in ENDS)
    pos = (a, b, c, e) if d["strand"] == "+" else (-b, -a, -e, -c)
    if (not d["chrom"] or d["strand"] not in ("+", "-") or min(a, c) < 1
            or not pos[0] <= pos[1] < pos[2] <= pos[3]):
        raise ValueError((d["duplex_id"], "双臂坐标或链错误"))
    return pos


def check_groups(pairs, loci, neighbors):
    """同一 L 内两两相邻。非完全相连的组应各自保留 L，共享同一冲突编号。"""
    members, chains = defaultdict(set), defaultdict(set)
    for key, d in pairs.items():
        locus = d["locus_id"]
        members[locus].add(key)
        if loci[locus]["conflict_id"]:
            chains[loci[locus]["conflict_id"]].add(key)
    if members.keys() != loci.keys():
        raise ValueError("05b 位点集合不符")
    for lid, keys in members.items():
        row = loci[lid]
        listed = row["duplexes"].split(",")
        if (len(keys) != int(row["duplex_count"]) or len(listed) != len(keys) or set(listed) != keys
                or any((pairs[k]["chrom"], pairs[k]["strand"]) != (row["chrom"], row["strand"]) for k in keys)):
            raise ValueError((lid, "05b 位点归属错误"))
        if row["conflict_id"]:
            if len(keys) != 1:
                raise ValueError((lid, "链式冲突应保留独立位点"))
        elif any(neighbors[k] != keys for k in keys):
            raise ValueError((lid, "分组和直接相邻关系不一致"))
    for cid, keys in chains.items():
        reached, todo = set(), [min(keys)]
        while todo:
            k = todo.pop()
            if k not in reached:
                reached.add(k)
                todo.extend(neighbors[k] - reached)
        if reached != keys or all(neighbors[k] == keys for k in keys):
            raise ValueError((cid, "冲突组断开或组内实际两两相邻"))


def neighborhoods(pairs, loci, path):
    """返回每个 D 自身及其直接邻居。用四端坐标交叉检查 05b 是否漏边或错连。"""
    pos = {k: positions(d) for k, d in pairs.items()}
    # 同染色体同链的双臂四端均相差至多 1 nt 时，包含它们的原始前体必然相交。
    bins, expected = defaultdict(list), set()
    for key, d in pairs.items():
        chrom, strand = d["chrom"], d["strand"]
        first = pos[key][0]
        for x in range(first - 1, first + 2):
            for peer in bins.get((chrom, strand, x), ()):
                if pos[key] == pos[peer]:
                    raise ValueError((key, peer, "同链相同双臂坐标未去重"))
                if all(abs(i-j) <= 1 for i, j in zip(pos[key], pos[peer])):
                    expected.add(frozenset((key, peer)))
        bins[chrom, strand, first].append(key)

    neighbors = {k: {k} for k in pairs}
    with Path(path).open(newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        required = {"duplex_a","duplex_b","locus_a","locus_b","relation","same_locus","conflict_id",*SHIFTS}
        if not required.issubset(reader.fieldnames or ()):
            raise ValueError("05b relations.tsv 缺列")
        for r in reader:
            a, b = r["duplex_a"], r["duplex_b"]
            if a == b or a not in pairs or b not in pairs:
                raise ValueError((a, b, "双臂关系编号错误"))
            la, lb = pairs[a]["locus_id"], pairs[b]["locus_id"]
            shifts = tuple(j-i for i, j in zip(pos[a], pos[b]))
            near = max(map(abs, shifts)) <= 1
            if ((la, lb) != (r["locus_a"], r["locus_b"]) or r["same_locus"] != str(int(la == lb))
                    or any(pairs[a][k] != pairs[b][k] for k in ("chrom", "strand"))
                    or tuple(int(r[k]) for k in SHIFTS) != shifts
                    or (r["relation"] == "within_1nt") != near):
                raise ValueError((a, b, "05b 关系与双臂坐标不符"))
            if not near:
                continue
            edge = frozenset((a, b))
            if edge not in expected or any(loci[k]["conflict_id"] != r["conflict_id"] for k in (la, lb)):
                raise ValueError((a, b, "相邻关系重复或冲突编号不符"))
            expected.remove(edge)
            neighbors[a].add(b)
            neighbors[b].add(a)
    if expected:
        raise ValueError(("05b 缺少直接相邻关系", sorted(next(iter(expected)))))
    check_groups(pairs, loci, neighbors)
    return neighbors


def replicated(d):
    """只使用通过窗口内、同库两臂精确复现的独立文库数。"""
    return d["result"] == "Pass" and d["exact_n"] >= (4 if d["long_review"] else 2)


def resolve(rows):
    """候选包含本位点及其直接邻居。未评分、评分失败和精确支持不足分开记录。"""
    if any(r["result"] == "NOT_SCORED" for r in rows):
        return ("not_scored" if all(r["result"] == "NOT_SCORED" for r in rows) else "incomplete"), ""
    passed = [r for r in rows if r["result"] == "Pass"]
    if not passed:
        return "none_pass", ""
    strong = [r for r in passed if replicated(r)]
    if not strong:
        return ("insufficient_replication" if len(passed) == 1 else "unresolved"), ""
    if len(strong) == 1:
        status = "single" if len(rows) == 1 else "one_pass" if len(passed) == 1 else "one_replicated"
        return status, strong[0]["duplex_id"]
    end = "_start" if rows[0]["strand"] == "+" else "_end"
    if any(len({r[side+end] for r in strong}) > 1 for side in ("5p", "3p")):
        return "multiple_5prime", ""
    return "multiple_3prime", ""


def guide_difference(strong):
    # 描述的是优势成熟臂本身。仅星链变化也保留原有保守分级。
    arms = {r["dominant"] for r in strong}
    if "" in arms or not all(r["stable"] for r in strong):
        return "arm_uncertain"
    if len(arms) > 1:
        return "arm_switch"
    arm = next(iter(arms))
    start = arm + ("_start" if strong[0]["strand"] == "+" else "_end")
    if len({r[start] for r in strong}) > 1:
        return "guide_5prime"
    return "guide_3prime" if len({r["guide_seq"] for r in strong}) > 1 else "star_only"


def decision(members, neighbors, by_id):
    # 05b 中普通位点是完全相连的一组，链式冲突中每个 L 只有一个 D。
    keys = neighbors[members[0]["duplex_id"]]
    rows = [by_id[k] for k in sorted(keys)]
    strong = [r for r in rows if replicated(r)]
    missing = sum(r["result"] == "NOT_SCORED" for r in rows)
    status, preferred = resolve(rows)
    detail = ""
    if not missing and strong and not any(replicated(r) for r in members):
        # 本 L 自身没有有效模型。不能借一个失败或弱支持的中间节点裁决两个远端模型。
        status, preferred = "neighbor_only", ""
    elif len(strong) > 1 and not missing:
        detail = guide_difference(strong)
    return dict(boundary=status, preferred=preferred, guide_difference=detail,
                candidate_count=len(rows), pass_count=sum(r["result"] == "Pass" for r in rows),
                replicated_count=len(strong), unscored_count=missing,
                candidate_ids=",".join(sorted(keys)),
                replicated_ids=",".join(r["duplex_id"] for r in strong))
