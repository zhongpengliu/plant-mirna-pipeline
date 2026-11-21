#!/usr/bin/env python3
"""MiRNATarget 正式预测：搜索 → 作者解析/评分 → 恢复原编号和实际比对坐标。

输入由同级主入口准备；目录和日志由 _common.sh 创建，不安装或下载软件。
保留作者罚分规则及原始输出；解析时保留原始对齐列，异宽输入拒绝评分，不猜补。
"""

import argparse
from contextlib import closing
import csv
import hashlib
import json
import math
import os
import re
import shutil
import sqlite3
import subprocess
import sys
from pathlib import Path


UPSTREAM_COMMIT = "ea5d66e5c547bda2d171af0a9451b7d72a78ac44"
ERROR = re.compile(r"\b(?:error|fatal|cannot|aborted|segmentation|traceback)\b|not found|"
                   r"Did not match anything|Could not open", re.I)
QUERY = re.compile(r"^\s*(\d+)>>>(\S+) - (\d+) nt(?:\s.*)?$")
TARGET = re.compile(r"^>>(\S+) .*\((\d+) nt\)$")
OVERLAP = re.compile(r"^Smith-Waterman.*\((\d+)-(\d+):(\d+)-(\d+)\)$")
SCORE_HEADER = ("#query_id", "subject_id", "match_aln", "query_aln", "subject_aln",
                "q_start", "q_end", "s_start", "s_end", "expect_value", "strand")
OUTPUT_HEADER = ("mature_id", "transcript_id", "target_start", "target_end", "strand",
                 "penalty_score", "mature_start", "mature_end", "query_rc_start",
                 "query_rc_end", "tool_query_id", "tool_transcript_id", "source_subject_id",
                 "source_q_start", "source_q_end", "source_s_start", "source_s_end",
                 "match_aln", "query_rc_aln", "subject_aln")


def fasta(path):
    records, name, parts = {}, None, []
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(parts)
                name, parts = line[1:].strip(), []
                if not name or any(c.isspace() for c in name) or name in records:
                    raise ValueError(f"Invalid or duplicate FASTA ID in {path}: {name}")
            elif line.strip():
                if name is None:
                    raise ValueError(f"Sequence without FASTA header: {path}")
                parts.append(line.strip())
    if name is not None:
        records[name] = "".join(parts)
    if not records or any(not s for s in records.values()):
        raise ValueError(f"Empty FASTA input or sequence: {path}")
    return records


def file_sha256(path):
    """分块计算输入指纹，不额外将整份转录本读入内存。"""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def id_mapping(path, mature, transcripts):
    mapping = {}
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = (row["sequence_type"], row["tool_id"])
            if key in mapping:
                raise ValueError(f"Duplicate ID map entry: {key}")
            mapping[key] = (row["original_id"], int(row["length_nt"]))
    expected = {(kind, key): len(sequence) for kind, records in
                (("mature", mature), ("transcripts", transcripts))
                for key, sequence in records.items()}
    if mapping.keys() != expected.keys() or any(mapping[k][1] != v for k, v in expected.items()):
        raise ValueError("ID map does not exactly match all prepared input IDs/lengths")
    return mapping


def execute(command, output, log):
    """Keep stage stdout/stderr even when a program fails or exits zero on error."""
    print(f"运行 {command[0]}；诊断日志：{log}", flush=True)
    print("实际命令：" + " ".join(map(str, command)), flush=True)
    partial = output.with_suffix(output.suffix + ".partial")
    with partial.open("w") as stdout, log.open("w") as stderr:
        result = subprocess.run(list(map(str, command)), stdout=stdout, stderr=stderr)
    if result.returncode:
        raise RuntimeError(f"{command[0]} failed ({result.returncode}); see {log}")
    # 作者的 verbose 日志可能很大，逐行核查，避免一次性加载到内存。
    with log.open() as diagnostics:
        reported_error = any(ERROR.search(line) for line in diagnostics)
    if reported_error:
        raise RuntimeError(f"{command[0]} reported an error despite exit zero; see {log}")
    partial.replace(output)


def source_coordinates(path, database, mature, transcripts):
    """Index raw SW ranges, emulating only the parser's synthetic suffix numbering.

    The index lives on disk, so large candidate sets do not need a Python dictionary.
    Source extrapolation (s_end += full query length) is retained solely as a join
    key. Actual transcript coordinates always come from the raw overlap header.
    """
    database.execute("CREATE TABLE ranges (q TEXT, target TEXT, qs INT, qe INT, ss INT, se INT, "
                     "raw_target TEXT, raw_qs INT, raw_qe INT, raw_ss INT, raw_se INT)")
    seen, index, query, target, count = [], 0, None, None, 0
    summary_queries = summary_library = None
    footer, reported = False, False
    with path.open() as handle:
        for line in handle:
            line = line.rstrip()
            if ERROR.search(line) and not line.startswith("#"):
                raise ValueError(f"SSEARCH error in stdout: {line}")
            match = QUERY.match(line)
            if match:
                if query is not None and not reported:
                    raise ValueError(f"Incomplete SSEARCH query report: {query}")
                ordinal, query, length = match.groups()
                if int(ordinal) != len(seen) + 1 or query not in mature or int(length) != len(mature[query]):
                    raise ValueError(f"Unexpected SSEARCH query header: {line}")
                seen.append(query)
                index, target, reported = 0, None, False
                continue
            if "The best scores are:" in line or "No sequences" in line:
                reported = True
            match = TARGET.match(line)
            if match:
                raw_target, length = match.groups()
                if query is None or raw_target not in transcripts or int(length) != len(transcripts[raw_target]):
                    raise ValueError(f"Unexpected SSEARCH target header: {line}")
                index += 1
                target = raw_target + "_" + str(index)
                continue
            if line == ">--":
                index += 1  # Upstream keeps curr_target unchanged for additional local alignments.
            match = OVERLAP.match(line)
            if match:
                if query is None or target is None:
                    raise ValueError("SSEARCH overlap without query/target header")
                qs, qe, ss, se = map(int, match.groups())
                if not (1 <= qs <= qe <= len(mature[query]) and 1 <= ss <= se <= len(transcripts[raw_target])):
                    raise ValueError(f"Invalid or reverse-strand raw alignment range: {line}")
                database.execute("INSERT INTO ranges VALUES (?,?,?,?,?,?,?,?,?,?,?)",
                                 (query, target, qe, qs, ss - (qs - 1), se + len(mature[query]),
                                  raw_target, qs, qe, ss, se))
                count += 1
            match = re.match(r"^\s*\d+ residues in\s+(\d+) query\s+sequences\s*$", line)
            if match:
                summary_queries = int(match.group(1))
            match = re.match(r"^\s*\d+ residues in\s+(\d+) library sequences\s*$", line)
            if match:
                summary_library = int(match.group(1))
            footer = footer or line.startswith("Function used was SSEARCH")
    if (seen != list(mature) or not reported or summary_queries != len(mature)
            or summary_library != len(transcripts) or not footer):
        raise ValueError("SSEARCH output incomplete: query IDs/order, report, counts or final footer missing")
    database.execute("CREATE INDEX ranges_lookup ON ranges(q,target,qs,qe,ss,se)")
    database.commit()
    return count


def lookup(row, database):
    rows = database.execute("SELECT DISTINCT raw_target,raw_qs,raw_qe,raw_ss,raw_se FROM ranges "
                            "WHERE q=? AND target=? AND qs=? AND qe=? AND ss=? AND se=?",
                            (row[0], row[1], *map(int, row[5:9]))).fetchall()
    if len(rows) != 1:
        raise ValueError(f"Parsed/scored alignment does not uniquely match raw SW coordinates: {row[:2]}")
    return rows[0]


def parsed_rows(path):
    with path.open() as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if len(row) != 11 or row[9] != "+" or any(not value for value in row[:2]):
                raise ValueError(f"Malformed upstream parsed row: {row}")
            # 三串必须保留相同的显示列；旧解析表丢失空格后不能安全反推。
            if not row[2] or len({len(value) for value in row[2:5]}) != 1:
                raise ValueError("Unequal alignment widths; reparse original SSEARCH output")
            if not set(row[2]) <= set(" :."):
                raise ValueError("Malformed or wrapped upstream alignment strings")
            yield row


def collect_parsed(path, database, expected, minimum, maximum):
    """只读一遍解析表：核对原比对和等宽对齐列，登记评分来源并统计候选。"""
    database.execute("CREATE TABLE parsed (q TEXT,target TEXT,aln TEXT,qa TEXT,sa TEXT,"
                     "qs TEXT,qe TEXT,ss TEXT,se TEXT,strand TEXT,hsp TEXT)")
    count, uneven = 0, 0
    eligible = set()
    for row in parsed_rows(path):
        lookup(row, database)
        int(row[10])
        database.execute("INSERT INTO parsed VALUES (?,?,?,?,?,?,?,?,?,?,?)", row)
        if minimum <= len(row[4].replace(" ", "")) <= maximum:
            # 原作者去重键：只去掉目标编号最后一段数字后缀，规则不改变。
            eligible.add((row[9], row[0], re.sub(r"_\d+$", "", row[1]), *row[5:9]))
        uneven += len(row[2]) != len(row[3]) or len(row[2]) != len(row[4])
        count += 1
    if count != expected:
        raise ValueError(f"Upstream parser silently lost alignments: raw={expected}, parsed={count}")
    database.execute("CREATE INDEX parsed_lookup ON parsed(q,target,qs,qe,ss,se)")
    return {"count": count, "eligible": len(eligible), "uneven_width": uneven}


def restore(scored, output, database, mapping, mature):
    """原分数照录；对照已登记的来源，恢复名称及原始 SSEARCH 局部比对范围。"""
    count = 0
    partial = output.with_suffix(".tsv.partial")
    with scored.open() as source, partial.open("w", newline="") as target:
        reader, writer = csv.reader(source, delimiter="\t"), csv.writer(target, delimiter="\t", lineterminator="\n")
        if tuple(next(reader, ())) != SCORE_HEADER:
            raise ValueError("Missing/malformed upstream score header")
        writer.writerow(OUTPUT_HEADER)
        for row in reader:
            if len(row) != 11 or row[10] != "+":
                raise ValueError(f"Malformed upstream scored row: {row}")
            raw_target, qs, qe, ss, se = lookup(row, database)
            original = database.execute("SELECT 1 FROM parsed WHERE q=? AND target=? AND aln=? AND qa=? "
                                        "AND sa=? AND qs=? AND qe=? AND ss=? AND se=? AND strand=?",
                                        (*row[:9], row[10])).fetchone()
            penalty = float(row[9])
            if not original or not math.isfinite(penalty) or not 0 <= penalty <= 5:
                raise ValueError("Scored row missing from parsed source or has invalid penalty")
            length = len(mature[row[0]])
            writer.writerow((mapping[("mature", row[0])][0], mapping[("transcripts", raw_target)][0],
                             ss, se, "+", row[9], length - qe + 1, length - qs + 1, qs, qe,
                             row[0], raw_target, row[1], *row[5:9], *row[2:5]))
            count += 1
    partial.replace(output)
    return count


def run(args):
    prefix = Path(os.environ.get("CONDA_PREFIX", "/missing-mirnatarget-environment")).resolve()
    for command in ("ssearch36", "mirnatarget-parse-ssearch", "mirnatarget-score"):
        executable = shutil.which(command)
        if executable is None:
            raise RuntimeError(f"Missing {command} in mirna-mirnatarget; 请先运行项目正常 00 环境安装入口。")
        if Path(executable).parent.resolve() != (prefix / "bin").resolve():
            raise RuntimeError(f"Command {command} is outside selected environment: {prefix}")
    # 固定的内部路径由当前脚本位置推导，不再经 Shell 重复传递。
    project = Path(__file__).resolve().parents[4]
    shared = Path(os.environ.get("MIRNA_SHARED_ROOT", Path.home() / ".local/share/plant-mirna")).resolve()
    subprocess.run([sys.executable, str(project / "modules/09_target_prediction/lib/install/mirnatarget_source.py"),
                    "verify", "--shared", str(shared), "--prefix", str(prefix),
                    "--patch", str(project / "modules/09_target_prediction/lib/install/patches/mirnatarget_runtime.patch")], check=True)
    installation = json.loads((shared / "metadata/MiRNATarget.installation.json").read_text())
    mature = fasta(args.input_dir / "mature.fa")
    transcripts = fasta(args.input_dir / "transcripts.fa")
    if any(not set(sequence) <= set("ACGT") for sequence in mature.values()):
        raise ValueError("Prepared mature input must contain uppercase A/C/G/T")
    mapping = id_mapping(args.id_map, mature, transcripts)
    os.chdir(args.work_dir)
    with Path("mature_rc.fa").open("w") as handle:
        for name, sequence in mature.items():
            handle.write(f">{name}\n{sequence.translate(str.maketrans('ACGT', 'TGCA'))[::-1]}\n")
    Path("transcripts.fa").symlink_to(args.input_dir / "transcripts.fa")
    # -N is a block length, not database size. Avoid splitting individual transcripts;
    # then count-sized descriptions/alignments include every library entry within -E.
    block_length = max(20000, max(map(len, transcripts.values())) + 100)
    command = ["ssearch36", "-f", "-8", "-g", "-3", "-E", "10000", "-T", str(args.threads),
               "-b", str(len(transcripts)), "-d", str(len(transcripts)), "-r", "+4/-3", "-n", "-U",
               "-W", "10", "-N", str(block_length), "mature_rc.fa", "transcripts.fa"]
    raw, parsed, scored = (args.results_dir / name for name in
                           ("ssearch.raw.txt", "alignments.raw.tsv", "targets.raw.tsv"))
    execute(command, raw, args.log_dir / "ssearch.stderr.log")
    with closing(sqlite3.connect(args.work_dir / "coordinates.sqlite")) as database, database:
        alignments = source_coordinates(raw, database, mature, transcripts)
        execute(["mirnatarget-parse-ssearch", "-i", raw], parsed, args.log_dir / "parse.stderr.log")
        minimum, maximum = min(map(len, mature.values())), max(map(len, mature.values())) + 1
        parsed_stats = collect_parsed(parsed, database, alignments, minimum, maximum)
        # All original penalty defaults remain intact; length gates cover ALL inputs.
        # --verbose gives a processing record for each length-eligible unique candidate.
        score_command = ["mirnatarget-score", "-i", parsed, "--minimum_alignment_length", str(minimum),
                         "--maximum_alignment_length", str(maximum), "--keep_target_suffix", "--verbose"]
        execute(score_command, scored, args.log_dir / "score.stderr.log")
        with (args.log_dir / "score.stderr.log").open() as handle:
            processing = sum(line.startswith("Processing: ") for line in handle)
        if processing != parsed_stats["eligible"]:
            raise ValueError(f"Scorer did not process all eligible candidates: {processing}/{parsed_stats['eligible']}")
        accepted = restore(scored, args.results_dir / "targets.tsv", database, mapping, mature)
    summary = {"upstream_commit": UPSTREAM_COMMIT, "mature_count": len(mature),
               "transcript_count": len(transcripts), "processed_queries": len(mature),
               "raw_alignments": alignments, "parsed_alignments": parsed_stats["count"],
               "length_eligible_unique_alignments": parsed_stats["eligible"], "scored_candidates": processing,
               "unequal_alignment_width_rows": parsed_stats["uneven_width"],
               "scoring_revision": installation["scoring_revision"],
               "patch_sha256": installation["patch_sha256"],
               "score_policy": "Preserve raw SSEARCH alignment columns; reject unequal widths; upstream penalty rules unchanged",
               "accepted_targets": accepted, "minimum_alignment_length": minimum,
               "maximum_alignment_length": maximum, "ssearch_block_length": block_length,
               "ssearch_command": command, "score_command": list(map(str, score_command)),
               "input_sha256": {str(p): file_sha256(p) for p in
                                (args.input_dir / "mature.fa", args.input_dir / "transcripts.fa", args.id_map)}}
    (args.results_dir / "SUMMARY.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    print(f"MiRNATarget：{len(mature)} 条成熟序列；{alignments} 条原始比对；{accepted} 条通过记录。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("input-dir", "id-map", "work-dir", "results-dir", "log-dir"):
        parser.add_argument("--" + name, type=lambda value: Path(value).resolve(), required=True)
    parser.add_argument("--threads", type=int, required=True)
    options = parser.parse_args()
    if options.threads < 1:
        parser.error("threads must be positive")
    try:
        run(options)
    except (OSError, ValueError, RuntimeError, sqlite3.Error, subprocess.CalledProcessError) as error:
        print(f"MiRNATarget failed: {error}", file=sys.stderr)
        sys.exit(1)
