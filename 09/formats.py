"""保留原流程三个解析器的列宽、方向、跨度及完整性检查。"""

from decimal import Decimal, InvalidOperation
from pathlib import Path
import re
import math


_BASES = re.compile(r"[ACGTURYSWKMBDHVN-]+", re.IGNORECASE)
_INTEGER = re.compile(r"-?\d+")


def _error(path, line, message):
    return ValueError(f"{path}:{line}: {message}")


def _rows(path, width, tool, no_results=False):
    with Path(path).open(encoding="utf-8") as handle:
        for line_number, raw in enumerate(handle, 1):
            line = raw.rstrip("\r\n")
            if not line.strip():
                continue
            if no_results and re.fullmatch(r"No results for \S+", line):
                continue
            fields = line.split("\t")
            if len(fields) != width:
                raise _error(path, line_number, f"{tool} 应为 {width} 列 TAB 文本")
            yield line_number, fields


def _number(value, path, line, label, nonnegative=True):
    try:
        number = Decimal(value)
    except InvalidOperation:
        raise _error(path, line, f"{label} 不是数值: {value!r}") from None
    if not value.strip() or not number.is_finite() or (nonnegative and number < 0):
        raise _error(path, line, f"{label} 数值无效: {value!r}")


def _record(path, line, tool, query, target, raw_start, raw_end, score,
            mirna_aln, target_aln, strand):
    if not query.strip() or not target.strip():
        raise _error(path, line, "miRNA 或 target ID 为空")
    if not _INTEGER.fullmatch(raw_start) or not _INTEGER.fullmatch(raw_end):
        raise _error(path, line, "起止坐标必须是整数")
    _number(score, path, line, "score")
    if not _BASES.fullmatch(mirna_aln) or not _BASES.fullmatch(target_aln):
        raise _error(path, line, "配对序列含未知字符或为空")
    if len(mirna_aln) != len(target_aln):
        raise _error(path, line, "miRNA 和 target 配对列数不同")
    if not mirna_aln.replace("-", "") or not target_aln.replace("-", ""):
        raise _error(path, line, "配对序列不能仅含 gap")
    if any(a == b == "-" for a, b in zip(mirna_aln, target_aln)):
        raise _error(path, line, "同一配对列不能两侧均为 gap")
    return {
        "tool": tool, "query_id": query.split()[0], "target_id": target.split()[0],
        "start": None, "end": None, "score": score,
        "mirna_aln": mirna_aln, "target_aln": target_aln,
        "strand": strand, "source_line": line,
        "raw_start": raw_start, "raw_end": raw_end,
    }


def _coordinates(record, expected_span):
    start, end = int(record["raw_start"]), int(record["raw_end"])
    notes = []
    if record["strand"] == "-":
        # 两个工具均已折回输入坐标，但展示串属于其反向互补链，不能作为正向转录本靶点。
        notes.append("reverse_strand_target: 配对展示属于输入目标的反向互补链")
    if start < 1 or end < start:
        notes.append("invalid_target_interval: 原始坐标不是有效的 1-based 闭区间")
    elif end - start + 1 != expected_span:
        notes.append("coordinate_span_mismatch: 原始坐标跨度与官方输出公式不符")
    if notes:
        record["notes"] = notes
        return
    record["start"] = start
    record["end"] = start + len(record["target_aln"].replace("-", "")) - 1


def read_targetfinder(path):
    """读取无表头九列 table；No results for <query> 是合法零命中。"""
    # 官方 targetfinder.pl::get_coords 先删除 target_seq 的 gap 再定位，
    # start=前缀长度+1，end=start+去 gap 靶序列长度-1；miR_seq 已是 3′→5′。
    # https://github.com/carringtonlab/TargetFinder/blob/master/targetfinder.pl
    for line, fields in _rows(path, 9, "TargetFinder", no_results=True):
        query, target, start, end, strand, score, target_aln, pairing, mirna_aln = fields
        if strand not in ("+", "-"):
            raise _error(path, line, "TargetFinder strand 必须是 + 或 -")
        record = _record(path, line, "TargetFinder", query, target, start, end,
                         score, mirna_aln, target_aln, strand)
        if len(pairing) != len(target_aln) or any(c not in " .:" for c in pairing):
            raise _error(path, line, "TargetFinder 配对符号列残缺或含未知字符")
        record["pairing_aln"] = pairing
        _coordinates(record, len(target_aln.replace("-", "")))
        if record["start"] is not None:
            record["coordinate_method"] = "reported_target_interval"
        yield record


def read_srnaminer(path):
    """读取 sRNAminer 1.1.2 无表头十列结果，不改变原评分。"""
    # 官方 1.1.2 JAR TargetSoEngine.process: s=subject_display_start+前导 query gap，
    # e=s+trimmed_query.length()-1（含 gap）；第7列=reverse(complement(query,true))，
    # 是真实 miRNA 5′→3′，故只反转该列；第8列保持 target 5′→3′。
    # 正向起点为锚，把显示列跨度换成目标碱基数；原坐标始终保留，FASTA 核验由统一层负责。
    # https://github.com/kli28/sRNAminer/releases/tag/v1.1.2
    for line, fields in _rows(path, 10, "sRNAminer"):
        query, target, raw_strand, start, end, score, mirna, target_aln, evalue, bits = fields
        if raw_strand not in ("1", "-1"):
            raise _error(path, line, "sRNAminer strand 必须是 1 或 -1")
        record = _record(path, line, "sRNAminer", query, target, start, end,
                         score, mirna[::-1], target_aln, "+" if raw_strand == "1" else "-")
        _number(evalue, path, line, "E-value")
        _number(bits, path, line, "bit score", nonnegative=False)
        record.update(evalue=evalue, bit_score=bits)
        _coordinates(record, len(target_aln))
        if record["start"] is not None:
            record["coordinate_method"] = "display_columns_to_target_bases"
        yield record


PS_HEADER = re.compile(r"^>(\S+)\s+Score:\s+(\S+)\s+(\S+)\s*$")
PS_QUERY = re.compile(r"^Query:\s+(\d+)\s+([A-Za-z-]+)\s+(\d+)\s*$")
PS_SUBJECT = re.compile(r"^Sbjct:\s+(\d+)\s+([A-Za-z-]+)\s+(\d+)\s*$")
BASES = frozenset("ACGTURYSWKMBDHVN-")
def _score(value, path, line):
    try:
        valid = bool(value) and math.isfinite(float(value))
    except ValueError:
        valid = False
    if not valid:
        raise _error(path, line, "Invalid original score")
    return value


def _alignment(value, path, line, *, spaces=False):
    value = value.upper().replace(" ", "-") if spaces else value.upper()
    if not value or not set(value) <= BASES:
        raise _error(path, line, "Malformed alignment sequence")
    return value


def _ungapped(value):
    return len(value.replace("-", ""))


def _psrobot_record(lines, path):
    line, header = lines[0]
    match = PS_HEADER.fullmatch(header)
    if not match or len(lines) != 4:
        raise _error(path, line, "Incomplete/malformed psRobot alignment block")
    query_id, score, target_id = match.groups()
    query, subject = PS_QUERY.fullmatch(lines[1][1]), PS_SUBJECT.fullmatch(lines[3][1])
    if query is None or subject is None:
        raise _error(path, line, "Missing psRobot Query/Sbjct alignment")
    qs, qe = int(query[1]), int(query[3])
    ss, se = int(subject[1]), int(subject[3])
    qa = _alignment(query[2], path, lines[1][0])
    ta = _alignment(subject[2], path, lines[3][0])
    pairing = lines[2][1].strip()
    if len(qa) != len(ta) or len(pairing) != len(qa) or not set(pairing) <= set("|:*"):
        raise _error(path, line, "Malformed psRobot alignment columns")
    notes = []
    if not (1 <= qs <= qe and 1 <= se <= ss):
        notes.append("Unexpected psRobot coordinate direction")
    if qe - qs + 1 != _ungapped(qa) or ss - se + 1 != _ungapped(ta):
        notes.append("psRobot coordinate span disagrees with alignment")
    # 官方展示为 query 5′→3′、target 3′→5′；这里只反序，不互补。
    result = dict(tool="psRobot", query_id=query_id, target_id=target_id,
                  start=None if notes else se, end=None if notes else ss,
                  score=_score(score, path, line), mirna_aln=qa[::-1],
                  target_aln=ta[::-1], source_line=line,
                  raw_start=subject[1], raw_end=subject[3],
                  mature_start=qs, mature_end=qe)
    if notes:
        result["notes"] = "; ".join(notes)
    return result


def read_psrobot(path):
    """官方 v1.2 的多行 block；空文件合法，残缺块明确失败。"""
    path, block = Path(path), []
    with path.open(encoding="utf-8") as handle:
        for number, raw in enumerate(handle, 1):
            line = raw.rstrip("\r\n")
            if not line.strip():
                continue  # 官方块内及块间均有空白分隔行。
            if line.startswith(">") and block:
                yield _psrobot_record(block, path)
                block = []
            block.append((number, line))
        if block:
            yield _psrobot_record(block, path)
