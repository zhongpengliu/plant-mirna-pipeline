"""同染色体同链、原始前体相交的候选。只改变分组，绝不修改双臂。"""
from collections import defaultdict
from itertools import combinations


def overlaps(a, b):
    return a[0] <= b[1] and b[0] <= a[1]


def differences(a, b):
    """四个端点的有符号位移，按转录方向排列，正值表示向 3′ 侧移动。"""
    shift = []
    for x, y in [(a.p5, b.p5), (a.p3, b.p3)]:
        lo, hi = y.start-x.start, y.end-x.end
        shift.extend((lo, hi) if a.strand == "+" else (-hi, -lo))
    return tuple(shift)


def relation(a, b):
    # 调用者已确认同链、同染色体及原始前体相交。
    if max(map(abs, differences(a, b))) <= 1:
        return "within_1nt"
    if a.p5 == b.p5 or a.p3 == b.p3:
        return "one_arm_exact"
    # 同一段序列有时分别与上游和下游配对，5p / 3p 身份会互换。
    if a.p5 == b.p3 or a.p3 == b.p5:
        return "opposite_arm_exact"
    if overlaps(a.p5, b.p3) or overlaps(a.p3, b.p5):
        return "opposite_arm_overlap"
    hits = sum(overlaps(x, y) for x, y in ((a.p5, b.p5), (a.p3, b.p3)))
    return ("precursor_only", "one_arm_overlap", "both_arms_overlap")[hits]


def nearby(spans):
    bins = defaultdict(list)
    for p in spans:
        bins[p.chrom, p.strand].append(p)
    for key in sorted(bins):
        ordered = sorted(bins[key], key=lambda p: (spans[p][0], p))
        for i, a in enumerate(ordered):
            for j in range(i+1, len(ordered)):
                b = ordered[j]
                if spans[b][0] > spans[a][1]:
                    break
                yield a, b, relation(a, b)


def partition(spans):
    """只合并两两兼容的整组。A 连 B、B 连 C 但 A 不连 C 时三者分别保留。"""
    edges = {p: set() for p in spans}
    links = list(nearby(spans))
    for a, b, kind in links:
        if kind == "within_1nt":
            edges[a].add(b)
            edges[b].add(a)

    groups, conflicts, seen = [], {}, set()
    for seed in sorted(spans):
        if seed in seen:
            continue
        component, todo = set(), [seed]
        while todo:
            p = todo.pop()
            if p not in component:
                component.add(p)
                todo.extend(edges[p]-component)
        seen.update(component)
        sorted_pairs = tuple(sorted(component))
        if all(b in edges[a] for a, b in combinations(sorted_pairs, 2)):
            groups.append(sorted_pairs)
        else:
            conflict = f"C{len(set(conflicts.values()))+1:04d}"
            for p in sorted_pairs:
                groups.append((p,))
                conflicts[p] = conflict
    return sorted(groups), conflicts, links
