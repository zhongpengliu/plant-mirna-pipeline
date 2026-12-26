"""09c 核对比对展示和输入序列。坐标一律 1-based，按转录本 5′→3′ 方向。"""
import re


def project(guide, target, end, start):
    """从 miRNA 3′端开始计数。返回几何投影和 10/11 位的配对性质。"""
    q, t = end, start
    positions = {}
    for a, b in zip(guide, target, strict=True):
        if a != "-":
            if q in (10, 11):
                positions[q] = (t if b != "-" else None, a + b)
            q -= 1
        if b != "-":
            t += 1
    if len(positions) != 2:
        return "", "PARTIAL"
    left, pair11 = positions[11]
    right, pair10 = positions[10]
    if not left or not right or right != left + 1:
        return "", "GAP"
    pairs = {pair10, pair11}
    if pairs <= {"AT", "TA", "CG", "GC"}:
        return right, "WC"
    if pairs <= {"AT", "TA", "CG", "GC", "GT", "TG"}:
        return right, "WOBBLE"
    return right, "MISMATCH"


def genomic(tx, pos):
    """转录本碱基到基因组，03a 的外显子已经按转录方向排列。"""
    for exon in tx["exons"].split(","):
        a, b = map(int, exon.split("-"))
        if 1 <= pos <= b - a + 1:
            return a + pos - 1 if tx["strand"] == "+" else b - pos + 1
        pos -= b - a + 1
    raise ValueError(f"转录本坐标越界 {tx['transcript_id']}")


def bond(tx, pos):
    # 同时保存剪切键两侧，避免只看一个碱基而误并不同的外显子连接。
    return f"{tx['chrom']}:{tx['strand']}:{genomic(tx, pos-1)}>{genomic(tx, pos)}"


def normalize(hit, guide, tx, reference):
    qa = hit["mirna_aln"].upper().replace("U", "T")
    ta = hit["target_aln"].upper().replace("U", "T")
    fragment = qa.replace("-", "")[::-1]
    mature, start, end = guide["sequence"], hit["start"], hit["end"]
    ms, me = hit.get("mature_start"), hit.get("mature_end")
    if ms is None:
        matches = [m.start() for m in re.finditer(f"(?={fragment})", mature)]
        if len(matches) == 1:
            ms, me = matches[0] + 1, matches[0] + len(fragment)
    issue = []
    if not ms or not me or not 1 <= ms <= me <= len(mature) or mature[ms-1:me] != fragment:
        issue.append("GUIDE")
    if hit.get("notes") or hit.get("strand", "+") != "+" or not start or not end:
        issue.append("COORDINATES")
    elif not 1 <= start <= end <= len(reference) or reference[start-1:end] != ta.replace("-", ""):
        issue.append("TARGET")
    if set(ta) - set("ACGT-"):
        issue.append("AMBIGUOUS_BASE")
    if any(a == b == "-" for a, b in zip(qa, ta, strict=True)):
        issue.append("DOUBLE_GAP")
    # 无法核对的命中保留原始行号，不参与投票，也不在邻域重新搜索坐标。
    pos, center = ("", "UNCHECKED") if issue else project(qa, ta, me, start)
    return dict(tool=hit["tool"], source_line=hit["source_line"], sequence_id=guide["sequence_id"],
                grade=guide["grade"], transcript_id=tx["transcript_id"], gene_id=tx["gene_id"],
                raw_start=hit["raw_start"], raw_end=hit["raw_end"], raw_score=hit["score"],
                target_start=start or "", target_end=end or "", mature_start=ms or "", mature_end=me or "",
                mature_sequence=mature, mirna_aln_3to5=qa, target_aln_5to3=ta,
                eligible="NO" if issue else "YES", issue=";".join(issue), center=center,
                projected_10=pos, anchor=pos if center == "WC" else "",
                genomic_bond=bond(tx, pos) if pos else "")
