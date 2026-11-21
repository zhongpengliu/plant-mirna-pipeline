"""读取 psRobot 和修复版 MiRNATarget；保留分数，不推测缺失坐标。"""

import csv
import math
from pathlib import Path
import re


PS_HEADER = re.compile(r"^>(\S+)\s+Score:\s+(\S+)\s+(\S+)\s*$")
PS_QUERY = re.compile(r"^Query:\s+(\d+)\s+([A-Za-z-]+)\s+(\d+)\s*$")
PS_SUBJECT = re.compile(r"^Sbjct:\s+(\d+)\s+([A-Za-z-]+)\s+(\d+)\s*$")
BASES = frozenset("ACGTURYSWKMBDHVN-")
COMPLEMENT = str.maketrans("ACGTURYSWKMBDHVN", "TGCAAYRSWMKVHDBN")
MIRNATARGET_HEADER = (
    "mature_id", "transcript_id", "target_start", "target_end", "strand",
    "penalty_score", "mature_start", "mature_end", "query_rc_start",
    "query_rc_end", "tool_query_id", "tool_transcript_id", "source_subject_id",
    "source_q_start", "source_q_end", "source_s_start", "source_s_end",
    "match_aln", "query_rc_aln", "subject_aln",
)


def _error(path, line, message):
    return ValueError(f"{path}:{line}: {message}")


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


def _mirnatarget_record(row, path, line):
    if len(row) != len(MIRNATARGET_HEADER):
        raise _error(path, line, "MiRNATarget requires exactly 20 columns")
    values = dict(zip(MIRNATARGET_HEADER, row))
    if any(not values[key] or any(c.isspace() for c in values[key]) for key in
           ("mature_id", "transcript_id", "tool_query_id", "tool_transcript_id", "source_subject_id")):
        raise _error(path, line, "Missing/malformed MiRNATarget ID")
    if values["strand"] != "+":
        raise _error(path, line, "Unsupported MiRNATarget strand")
    keys = ("target_start", "target_end", "mature_start", "mature_end", "query_rc_start",
            "query_rc_end", "source_q_start", "source_q_end", "source_s_start", "source_s_end")
    try:
        coordinates = {key: int(values[key]) for key in keys}
    except ValueError as error:
        raise _error(path, line, "Noninteger MiRNATarget coordinate") from error
    qa = _alignment(values["query_rc_aln"], path, line)
    ta = _alignment(values["subject_aln"], path, line, spaces=True)
    pairing = values["match_aln"]
    if len({len(qa), len(ta), len(pairing)}) != 1 or not set(pairing) <= set(" :."):
        raise _error(path, line, "Unequal/malformed MiRNATarget alignment columns")
    ss, se, ms, me, qs, qe = (coordinates[key] for key in keys[:6])
    notes = []
    if not (1 <= ss <= se and 1 <= ms <= me and 1 <= qs <= qe):
        notes.append("Invalid MiRNATarget local coordinate range")
    # restore() 给出 L-qe+1、L-qs+1；展示串应含完整的反向互补查询。
    full_length = me + qs - 1
    if full_length != ms + qe - 1 or full_length != _ungapped(qa):
        notes.append("MiRNATarget query context does not locate local range uniquely")
    if not notes:
        columns = [i for i, base in enumerate(qa) if base != "-"]
        left, right = columns[qs - 1], columns[qe - 1] + 1
        qa, ta = qa[left:right], ta[left:right]
        if _ungapped(ta) != se - ss + 1:
            notes.append("MiRNATarget local target span disagrees with cropped alignment")
    # query_rc 已反向互补：逐字互补即为同列的真实 miRNA 3′→5′。
    result = dict(tool="MiRNATarget", query_id=values["tool_query_id"],
                  target_id=values["tool_transcript_id"],
                  original_query_id=values["mature_id"], original_target_id=values["transcript_id"],
                  start=None if notes else ss, end=None if notes else se,
                  score=_score(values["penalty_score"], path, line),
                  mirna_aln=qa.translate(COMPLEMENT), target_aln=ta,
                  source_line=line, raw_start=values["target_start"], raw_end=values["target_end"],
                  mature_start=ms, mature_end=me, query_rc_start=qs, query_rc_end=qe)
    if notes:
        result["notes"] = "; ".join(notes)
    return result


def read_mirnatarget(path):
    """读取 02 修复版 targets.tsv；修订号与输入哈希由整合入口核验。"""
    path = Path(path)
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", strict=True)
        try:
            if tuple(next(reader, ())) != MIRNATARGET_HEADER:
                raise _error(path, 1, "Missing/malformed MiRNATarget 20-column header")
            for row in reader:
                yield _mirnatarget_record(row, path, reader.line_num)
        except csv.Error as error:
            raise _error(path, reader.line_num, "Malformed MiRNATarget TSV") from error
