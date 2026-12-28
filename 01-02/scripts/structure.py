"""用保守植物成熟序列核对插入两侧间隔，独立于固定接头的打分。"""
from collections import Counter, defaultdict
from pathlib import Path

from boundary import pct
from project import MIRNA_PANEL


def reference_gaps(hits, start, panel=MIRNA_PANEL, profile=None):
    """两端各搜索 0–8 nt。每条 read 至多一票，等长多解弃权。"""
    refs = {s for s in panel.read_bytes().splitlines() if s and not s.startswith(b">")}
    lengths = sorted({len(s) for s in refs}, reverse=True)
    counts = Counter()
    by_ref = defaultdict(Counter)
    ends = defaultdict(Counter)
    for seq, q, p, _ in hits:
        end = p + start
        for length in lengths:
            gap = end - length
            if not 0 <= gap <= 16:
                continue
            matches = [(i, seq[i:i+length]) for i in range(max(0, gap-8), min(8, gap)+1)
                       if seq[i:i+length] in refs]
            if matches:
                if len(matches) == 1:
                    i, ref = matches[0]
                    counts[i, gap-i] += 1
                    by_ref[ref][i, gap-i] += 1
                    ends[i, gap-i][seq[i+length:end]] += 1
                break
    # 平票不满足严格多数。仅为可复现地展示间隔，平票时按两端长度排序。
    five, three = min(counts, key=lambda pair: (-counts[pair], pair), default=("NA", "NA"))
    top = counts[five, three]
    n = sum(counts.values())
    if profile is not None:
        for pair, count in counts.most_common():
            tail, ntop = ends[pair].most_common(1)[0]
            profile.append(dict(gap5=pair[0], gap3=pair[1], reads=count, pct=pct(count, n),
                                references=sum(pair in x for x in by_ref.values()),
                                majority_in=sum(x[pair] > sum(x.values())/2 for x in by_ref.values()),
                                top_gap3_seq=tail.decode() or "-", top_gap3_reads=ntop))
    # 参考序列等权。单个高丰度 miRNA 不足以确认结构。
    agree = sum(c[five, three] > sum(c.values())/2 for c in by_ref.values())
    result = dict(gap5=five, gap3=three, ref_reads=n, mode_reads=top, mode_pct=pct(top, n) if n else "NA",
                  ref_sequences=len(by_ref), mode_sequences=agree)
    for label, pair in [("zero", (0, 0)), ("four", (4, 4))]:
        result[label+"_reads"] = counts[pair]
        result[label+"_refs"] = sum(pair in votes for votes in by_ref.values())

    # 去掉最丰富的一种参考。并列时先去掉对主模式贡献最大者，再按序列破平局。
    result.update(top_ref="NA", top_ref_reads=0, drop_top="NA")
    if by_ref:
        ref = max(by_ref, key=lambda s: (sum(by_ref[s].values()), by_ref[s][five, three], s))
        rest = counts - by_ref[ref]
        result.update(top_ref=ref.decode(), top_ref_reads=sum(by_ref[ref].values()))
        if enough(sum(rest.values()), len(by_ref)-1):
            pair, votes = rest.most_common(1)[0]
            result["drop_top"] = gap_label(*pair) if 2*votes > sum(rest.values()) else "NO_MAJORITY"
    result["strength"] = strength(result)
    return result


def gap_label(five, three):
    return f"{five}/{three}"


def enough(n, refs):
    return int(n) >= 30 and int(refs) >= 2


def supports(row, pair, minimum=0):
    """至少 30 条、两种参考，reads 与参考均须过半。比例按整数比较。"""
    n, refs = int(row["ref_reads"]), int(row["ref_sequences"])
    votes = int(row["mode_reads"])
    return ((str(row["gap5"]), str(row["gap3"])) == pair
            and enough(n, refs) and 2*int(row["mode_sequences"]) > refs
            and 2*votes > n and 100*votes >= minimum*n)


def gap_type(row):
    if supports(row, ("0", "0")):
        return "ZERO_GAP"
    if supports(row, ("4", "4")):
        return "FOUR_BASE_GAPS"
    return "STRUCTURE_UNRESOLVED"


def strength(row):
    """90% 只标识强支持，不替代两种分母的严格多数。"""
    if not enough(row["ref_reads"], row["ref_sequences"]):
        return "SPARSE"
    if supports(row, ("0", "0"), 90):
        return "STRONG_ZERO"
    return gap_type(row)


def structure_call(b, c, adapter_grade, documented=False):
    """C 只能验证，不更换切点。已知普通文库只能补足参考稀疏，不能推翻冲突。"""
    if adapter_grade != "PASS":
        return "FAIL", "UNRESOLVED_ADAPTER"
    if all(enough(r[k+"_reads"], r[k+"_refs"]) for r in (b, c) for k in ("zero", "four")):
        return "FAIL", "MIXED_0_4_GAPS"
    calls = []
    for r in (b, c):
        kind = gap_type(r)
        if documented and strength(r) == "SPARSE":
            # 即便有说明书，已有但偏向非零或打平的证据也不豁免。
            if int(r["ref_reads"]) and 2*int(r["zero_reads"]) <= int(r["ref_reads"]):
                return "FAIL", "DECLARED_STRUCTURE_CONFLICT"
            kind = "ZERO_GAP"
        calls.append(kind)
    if "STRUCTURE_UNRESOLVED" in calls:
        return "FAIL", "STRUCTURE_UNRESOLVED"
    if calls[0] != calls[1]:
        return "FAIL", "BC_STRUCTURE_CONFLICT"
    expected = "0/0" if calls[0] == "ZERO_GAP" else "4/4"
    if b["drop_top"] == c["drop_top"] and b["drop_top"] not in (expected, "NO_MAJORITY", "NA"):
        return "FAIL", "DOMINANT_REFERENCE_CONFLICT"
    return "PASS", calls[0]


def public_names(prefix):
    """只在盲测裁决后给相容序列标注公开名称，不据此认定具体试剂盒。"""
    lines = Path("references/known_adapters.fa").read_text().splitlines()
    return "|".join(h[1:].strip() for h, seq in zip(lines[::2], lines[1::2], strict=True)
                    if len(prefix) >= 12 and (seq.startswith(prefix) or prefix.startswith(seq))) or "-"
