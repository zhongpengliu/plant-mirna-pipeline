"""独立证据。锚点只负责定位，投票的碱基始终在锚点之外。"""
from collections import Counter, defaultdict
from statistics import fmean

from fastq_io import origin, records

GRADES = ["PASS", "WARN", "HOLD"]


def pct(part, total):
    return 100*part/total if total else 0.0


def grade(s, e, f, backgrounds, bias, drift=0):
    """百分数或百分点。边界值归较好一级，仅消除浮点末位误差。"""
    score = (s, e, f, backgrounds, -bias, -drift)
    for label, limits in [("PASS", (80, 80, 95, 1000, -5, -3)),
                          ("WARN", (50, 50, 90, 200, -10, -5))]:
        if all(value >= limit-1e-10 for value, limit in zip(score, limits)):
            return label
    return "HOLD"


def locate(path, anchor):
    """同一 read 中精确出现一次，包含重叠重复的 read 计入分母、不投票。"""
    key = anchor.encode()
    sizes, hits = Counter(), []
    sources = {}
    for header, seq, q in records(path):
        source = origin(header)
        source = sources.setdefault(source, source)
        sizes[source] += 1
        pos = seq.find(key)
        if pos >= 0 and seq.find(key, pos+1) < 0:
            hits.append((seq, q, pos, source))
    return sizes, hits


def usable(seq, q, i):
    return 0 <= i < len(seq) and q[i] >= 53 and seq[i] in b"ACGT"


def column(hits, offset):
    """offset 为与锚点首位的有符号距离。"""
    return Counter(seq[p+offset] for seq, q, p, _ in hits if usable(seq, q, p+offset))


def measure(hits, total, candidate, shift, columns):
    """shift 相对 A 集最早种子的起点。不同插入背景各一票，屏蔽争议位。"""
    start = shift - int(candidate["offset"])
    prefix = candidate["left"][shift+2:]
    expected = ord(prefix[0])
    votes, prev = columns[start], columns[start-1]
    valid = sum(votes.values())
    F = pct(votes[expected], valid)
    groups = defaultdict(lambda: [0, 0])
    for seq, q, p, _ in hits:
        i = p + start
        # 不让候选起点与检验起点之间的碱基定义新的 RNA 背景。
        end = min(i, p-int(candidate["offset"]))
        if end <= 0 or not usable(seq, q, i):
            continue
        background = seq[:end]
        if b"N" not in background:
            g = groups[background]
            g[0] += seq[i] == expected
            g[1] += 1
    equal = fmean(pct(a, n) for a, n in groups.values()) if groups else 0.0
    bias = abs(F - equal)
    S, E = pct(len(hits), total), pct(valid, len(hits))
    status = grade(S, E, F, len(groups), bias)

    # 只有从上游非固定列进入连续固定区，才支持这一边界。避免向 RNA 多切或少切。
    prev_F = pct(max(prev.values(), default=0), sum(prev.values()))
    prev_E = pct(sum(prev.values()), sum(p+start > 0 for _, _, p, _ in hits))
    support = [pct(columns[i][ord(b)], sum(columns[i].values()))
               for i, b in enumerate(prefix, start)]
    coverage = [pct(sum(columns[i].values()), len(hits)) for i in range(start, 0)]
    reason = []
    if status == "HOLD":
        reason.append("below_limits")
    if prev_F >= 90:
        reason.append("upstream_fixed")
    if min(support) < 90:
        reason.append("not_contiguous")
    if min(prev_E, min(coverage)) < 50:
        reason.append("insufficient_context")
    if reason:
        status = "HOLD"
    return dict(shift=shift, prefix=prefix+candidate["anchor"], reads=total,
                hits=len(hits), eligible=valid, matches=votes[expected],
                S_pct=S, E_pct=E, F_pct=F, backgrounds=len(groups),
                F_equal_pct=equal, bias_pp=bias, upstream_max_pct=prev_F,
                upstream_E_pct=prev_E, min_fixed_pct=min(support), min_E_pct=min(coverage),
                grade=status, reason="|".join(reason) or "-")


def evaluate(hits, total, candidate, shifts):
    cols = {i: column(hits, i) for i in range(-int(candidate["offset"])-3, 0)}
    return [measure(hits, total, candidate, i, cols) for i in shifts]


def choose(rows, candidates=None, data=None):
    """合并不同锚点支持的同一物理起点，保留一切有竞争力的不同切点。"""
    accepted = [r for r in rows if r["grade"] != "HOLD"]
    strong = [r for r in accepted if r["grade"] == "PASS"]
    if not strong:
        return None
    best = max(strong, key=lambda r: len(r["prefix"]))
    accepted.remove(best)
    for other in accepted:
        if not candidates or best["family"] == other["family"]:
            return None
        a, b = best["prefix"], other["prefix"]
        if not (a.startswith(b) or b.startswith(a)):
            return None
        # 在同一条 B read 上，两个锚点都唯一出现时须导向同一碱基。
        ref, alt = candidates[best["family"]], candidates[other["family"]]
        key = alt["anchor"].encode()
        shared = 0
        for seq, _, p, _ in data[best["family"]][1]:
            pos = seq.find(key)
            if pos < 0 or seq.find(key, pos+1) >= 0:
                continue
            shared += 1
            if p + best["shift"] - int(ref["offset"]) != pos + other["shift"] - int(alt["offset"]):
                return None
        if not shared:
            return None
    return best


def confirm(b, c):
    drift = max(abs(float(b[k])-c[k]) for k in ("S_pct", "E_pct", "F_pct"))
    grade_c = grade(c["S_pct"], c["E_pct"], c["F_pct"], c["backgrounds"], c["bias_pp"], drift)
    return max([b["grade"], c["grade"], grade_c], key=GRADES.index), drift


def source_metrics(sizes, hits, start, base):
    """全来源及各来源按实际接头首位的原始 cycle 分解，不预设 RNA 长度。"""
    counts = defaultdict(Counter)
    for seq, q, p, source in hits:
        i = p + start
        for key in (source, "all"):
            for cycle in (0, i+1 if i >= 0 else -1):
                c = counts[key, cycle]
                c["hits"] += 1
                if usable(seq, q, i):
                    c["valid"] += 1
                    c["match"] += seq[i] == base
    for key, n in [*sorted(sizes.items()), ("all", sum(sizes.values()))]:
        for cycle in sorted({0} | {i for src, i in counts if src == key}):
            c = counts[key, cycle]
            yield key, dict(cycle=cycle or "all", reads=n, hits=c["hits"], valid=c["valid"],
                            matches=c["match"], hit_pct=pct(c["hits"], n),
                            E_pct=pct(c["valid"], c["hits"]), F_pct=pct(c["match"], c["valid"]))


def downstream(hits, frozen=None):
    """只描述锚点后的可见固定延伸，无法确定技术序列在试剂盒中的物理终点。"""
    tract = ""
    for pos in range(12, max((len(s)-p for s, _, p, _ in hits), default=12)):
        if frozen is not None and len(tract) == len(frozen):
            break
        votes = column(hits, pos)
        n = sum(votes.values())
        if not n or pct(n, len(hits)) < 50:
            break
        b, count = votes.most_common(1)[0]
        if pct(count, n) < 95 or (frozen is not None and chr(b) != frozen[len(tract)]):
            break
        tract += chr(b)
    return tract
