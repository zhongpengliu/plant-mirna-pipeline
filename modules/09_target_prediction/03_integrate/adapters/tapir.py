"""读取作者 hybrid_parser 普通 target 模式结果，并回查 compact 原记录。

依据固定提交 20df2c0 的 src/hybrid_parser 及 src_trh/{rnahybrid,
hybrid_core}.c：gx 已为 1-based；Perl 裁剪 query 两端的 gap 后没有更新 gx。
raw 很大，因此只扫描一次，只有过滤结果所需的桶才重建四行 consensus。
"""

from collections import defaultdict
from decimal import Decimal, InvalidOperation
import math
from pathlib import Path
import re


_FIELDS = (
    "miRNA", "target", "score", "mfe", "mfe_ratio", "start", "gap",
    "mismatch", "GU", "seed_gap", "seed_mismatch", "seed_GU", "miRNA_3'",
    "aln", "target_5'",
)
_RAW_FIELDS = (
    "target_id", "target_length", "mirna_id", "mirna_length", "mfe",
    "pvalue", "start", "target_upper", "target_lower", "mirna_lower",
    "mirna_upper", "mfe_ratio",
)
_COUNTS = ("gap", "mismatch", "GU", "seed_gap", "seed_mismatch", "seed_GU")
_ALIGNMENT = re.compile(r"[ACGTUN-]+\Z")
_RAW_ALIGNMENT = re.compile(r"[ACGTUN \t]*\Z")


def _error(path, line, message):
    return ValueError(f"TAPIR {path}:{line}: {message}")


def _is_id(value, prefix):
    return value.startswith(prefix) and bool(value[1:]) and value[1:].isascii() and value[1:].isdigit()


def _number(value, path, line, name):
    try:
        number = Decimal(value)
    except InvalidOperation:
        raise _error(path, line, f"invalid {name}: {value!r}") from None
    if not number.is_finite():
        raise _error(path, line, f"non-finite {name}: {value!r}")
    return number


def _bucket(fields):
    return fields["miRNA"], fields["target"], fields["start"]


def _signature(fields):
    return (_bucket(fields), fields["mfe"], fields["mfe_ratio"],
            fields["miRNA_3'"], fields["target_5'"])


def _filtered_records(path):
    records = []
    fields = {}
    source_line = 0
    with Path(path).open(encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, 1):
            line = raw_line.rstrip("\r\n")
            if not line.strip():
                continue
            if line.startswith("#"):
                if fields:
                    raise _error(path, line_number, "comment inside an unfinished record")
                continue
            if line == "//":
                if not fields:
                    raise _error(path, line_number, "record terminator without a record")
                missing = set(_FIELDS) - fields.keys()
                if missing:
                    raise _error(path, source_line, "incomplete filtered record; missing " + ", ".join(sorted(missing)))
                _validate_filtered(fields, path, source_line)
                records.append((source_line, fields))
                fields = {}
                continue
            parts = line.split(None, 1)
            if len(parts) != 2 or parts[0] not in _FIELDS:
                raise _error(path, line_number, "unrecognized filtered line (ordinary --mimic 0 format required)")
            name, value = parts[0], parts[1].strip()
            if not fields:
                if name != "miRNA":
                    raise _error(path, line_number, "filtered record must begin with miRNA")
                source_line = line_number
            if name in fields:
                raise _error(path, line_number, f"duplicate filtered field {name}")
            fields[name] = value
    if fields:
        raise _error(path, source_line, "unfinished filtered record; missing //")
    return records


def _validate_filtered(fields, path, line):
    if not _is_id(fields["miRNA"], "M") or not _is_id(fields["target"], "T"):
        raise _error(path, line, "expected short M/T tool identifiers")
    for name in ("start",) + _COUNTS:
        if not fields[name].isascii() or not fields[name].isdigit():
            raise _error(path, line, f"invalid nonnegative integer {name}")
    for name in ("score", "mfe", "mfe_ratio"):
        value = _number(fields[name], path, line, name)
        if name != "mfe" and value < 0:
            raise _error(path, line, f"negative {name}")
    if _number(fields["mfe_ratio"], path, line, "mfe_ratio") > 1:
        raise _error(path, line, "hybrid_parser must clamp mfe_ratio to 1")
    mirna, target, marks = (fields[name] for name in ("miRNA_3'", "target_5'", "aln"))
    if not _ALIGNMENT.fullmatch(mirna) or not _ALIGNMENT.fullmatch(target):
        raise _error(path, line, "invalid filtered alignment letters")
    if len(mirna) != len(target) or len(marks) != len(target) or set(marks) - set(".|o"):
        raise _error(path, line, "inconsistent filtered alignment columns")
    if mirna.startswith("-") or mirna.endswith("-") or not target.strip("-"):
        raise _error(path, line, "filtered alignment is not the author's query-trimmed fragment")


def _consensus(upper, lower, path, line):
    result = []
    for first, second in zip(upper, lower):
        first = " " if first.isspace() else first
        second = " " if second.isspace() else second
        if first != " " and second != " ":
            raise _error(path, line, "both compact alignment rows contain a base in one column")
        result.append(first if first != " " else second if second != " " else "-")
    return "".join(result)


def _matching_raw(path, wanted_buckets, wanted_signatures):
    matches = defaultdict(list)
    with Path(path).open(encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, 1):
            line = raw_line.rstrip("\r\n")
            if not line.strip():
                continue
            # 不拆分/存储所有 alignment；34 GB 文件的非候选行仅作轻量格式检查。
            head = line.split(":", 7)
            if len(head) != 8 or head[7].count(":") != 4:
                raise _error(path, line_number, "compact output must have exactly 12 colon-separated fields")
            if not _is_id(head[0], "T") or not _is_id(head[2], "M"):
                raise _error(path, line_number, "expected short M/T compact identifiers")
            if any(not head[index].isascii() or not head[index].isdigit() for index in (1, 3, 6)):
                raise _error(path, line_number, "invalid compact length/start")
            if head[1] == "0" or head[3] == "0":
                raise _error(path, line_number, "compact input lengths must be positive")
            try:
                scalar_values = (float(head[4]), float(head[5]), float(head[7].rsplit(":", 1)[1]))
            except ValueError:
                raise _error(path, line_number, "invalid compact mfe/pvalue/mfe_ratio") from None
            if not all(math.isfinite(value) for value in scalar_values):
                raise _error(path, line_number, "non-finite compact mfe/pvalue/mfe_ratio")
            bucket = head[2], head[0], head[6]
            if bucket not in wanted_buckets:
                continue
            values = head[:7] + head[7].split(":")
            rows = values[7:11]
            if any(not _RAW_ALIGNMENT.fullmatch(row) for row in rows) or len({len(row) for row in rows}) != 1:
                raise _error(path, line_number, "invalid compact four-row alignment")
            if not rows[0]:
                if values[6] != "0":
                    raise _error(path, line_number, "empty compact structure without the Nil start=0 sentinel")
                continue
            target = _consensus(rows[0], rows[1], path, line_number)
            mirna = _consensus(rows[3], rows[2], path, line_number)
            if len(mirna.replace("-", "")) != int(values[3]) or not target.strip("-"):
                raise _error(path, line_number, "compact consensus does not contain the complete query/target fragment")
            left = len(mirna) - len(mirna.lstrip("-"))
            right = len(mirna.rstrip("-"))
            ratio = "1" if _number(values[11], path, line_number, "mfe_ratio") > 1 else values[11]
            signature = bucket, values[4], ratio, mirna[left:right], target[left:right]
            if signature not in wanted_signatures:
                continue
            # gx 是 1-based，只有左侧被 Perl 裁掉的 target 真碱基需要加到 gx。
            raw_start = int(values[6])
            offset = len(target[:left].replace("-", ""))
            span = len(target[left:right].replace("-", ""))
            start = raw_start + offset if raw_start > 0 else None
            end = start + span - 1 if start is not None else None
            if raw_start > 0 and raw_start + len(target.replace("-", "")) - 1 > int(values[1]):
                raise _error(path, line_number, "compact target coordinates exceed target_length")
            matches[signature].append((start, end, line_number, dict(zip(_RAW_FIELDS, values))))
    return matches


def read_tapir(filtered_path, raw_path):
    """逐条返回统一字典；坐标不能唯一回查时保留记录并写 notes。

    ``raw_start`` 原样保留作者 start；作者没有 end 字段，``raw_end`` 留空。
    原过滤块和匹配的 12 个 raw 字段分别保存在 tapir_fields/tapir_raw_fields。
    空过滤结果无需扫描 raw。调用者仍须核验步骤 02 的运行状态及日志。
    """
    records = _filtered_records(filtered_path)
    if not Path(raw_path).is_file():
        raise ValueError(f"TAPIR raw output does not exist: {raw_path}")
    if not records:
        return
    grouped = defaultdict(list)
    for line, fields in records:
        grouped[_signature(fields)].append((line, fields))
    matches = _matching_raw(raw_path, {_bucket(fields) for _, fields in records}, set(grouped))
    positions = defaultdict(int)
    for line, fields in records:
        signature = _signature(fields)
        candidates = matches.get(signature, [])
        record = {
            "tool": "TAPIR", "query_id": fields["miRNA"], "target_id": fields["target"],
            "start": None, "end": None, "strand": "+", "score": fields["score"],
            "mirna_aln": fields["miRNA_3'"], "target_aln": fields["target_5'"],
            "source_line": line, "raw_start": fields["start"], "raw_end": "",
            "mfe": fields["mfe"], "mfe_ratio": fields["mfe_ratio"], "tapir_fields": fields,
        }
        if not candidates:
            record["notes"] = "No exact compact raw record matches this filtered alignment; coordinates unresolved."
        elif len(candidates) != len(grouped[signature]):
            record["notes"] = ("Filtered/raw record multiplicity differs; exact raw correspondence is unresolved "
                               f"({len(grouped[signature])} filtered, {len(candidates)} raw).")
            record["tapir_raw_candidates"] = [candidate[3] for candidate in candidates]
        else:
            # 作者 parser 不改变原行顺序；完整 signature 的等量重复按原顺序对应。
            candidate = candidates[positions[signature]]
            positions[signature] += 1
            record["start"], record["end"], record["tapir_raw_source_line"], record["tapir_raw_fields"] = candidate
            if record["start"] is None:
                record["notes"] = "Compact start=0 is the author's Nil sentinel; no positive target interval can be assigned."
        yield record
