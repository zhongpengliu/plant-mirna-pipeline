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
    (five, three), top = counts.most_common(1)[0] if counts else (("NA", "NA"), 0)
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
    return dict(gap5=five, gap3=three, ref_reads=n, mode_reads=top, mode_pct=pct(top, n),
                ref_sequences=len(by_ref), mode_sequences=agree)


def supports(row, pair, minimum=0):
    """至少 30 条、两种参考，reads 与参考均须过半。比例按整数比较。"""
    n, refs = int(row["ref_reads"]), int(row["ref_sequences"])
    votes = int(row["mode_reads"])
    return ((str(row["gap5"]), str(row["gap3"])) == pair
            and n >= 30 and refs >= 2 and 2*int(row["mode_sequences"]) > refs
            and 2*votes > n and 100*votes >= minimum*n)


def gap_type(row):
    if supports(row, ("0", "0"), 90):
        return "ZERO_GAP"
    if supports(row, ("4", "4")):
        return "FOUR_BASE_GAPS"
    return "STRUCTURE_UNRESOLVED"


def structure_call(b, c, adapter_grade):
    """不读取预测器日志。只看 B、C 的真实间隔证据，4/4 仍需明确的建库声明。"""
    if adapter_grade != "PASS":
        return "FAIL", "UNRESOLVED_ADAPTER"
    evidence = gap_type(b)
    if evidence != "STRUCTURE_UNRESOLVED" and evidence == gap_type(c):
        return "PASS", evidence
    return "FAIL", "STRUCTURE_UNRESOLVED"


def public_names(prefix):
    """只在盲测裁决后给相容序列标注公开名称，不据此认定具体试剂盒。"""
    lines = Path("references/known_adapters.fa").read_text().splitlines()
    return "|".join(h[1:].strip() for h, seq in zip(lines[::2], lines[1::2], strict=True)
                    if len(prefix) >= 12 and (seq.startswith(prefix) or prefix.startswith(seq))) or "-"
