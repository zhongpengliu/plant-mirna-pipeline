#!/usr/bin/env python3
"""读取五路正式输出，恢复原编号，逐条核验转录本坐标和序列；不重新预测。"""

import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path
import re

from _shared import ROOT, TOOLS, FIELDS, inputs, sha256
from adapters.aligners import read_targetfinder, read_srnaminer
from adapters.others import read_psrobot, read_mirnatarget
from adapters.tapir import read_tapir


READERS = {"TargetFinder": read_targetfinder, "psRobot": read_psrobot,
           "sRNAminer": read_srnaminer, "MiRNATarget": read_mirnatarget}


def preflight(prediction):
    """核对完成标记及运行时的输入指纹，防止把不同批预测混在一起。"""
    expected = {name: sha256(prediction / "inputs" / relative) for name, relative in
                (("mature.fa", "sequences/mature.fa"),
                 ("transcripts.fa", "sequences/transcripts.fa"), ("id_map.tsv", "id_map.tsv"))}
    paths = []
    for tool, (folder, name) in TOOLS.items():
        branch = prediction / folder
        path = branch / "results" / name
        completed = branch / "results/complete.done"
        if not completed.is_file() or not path.is_file():
            raise ValueError(f"{tool} 未完成正式预测：{path}")
        if tool == "psRobot" and completed.read_text().strip() != "psRobot_tar_bounds_v1":
            raise ValueError("请使用 psRobot 边界修复版单独重跑 09/02 的 psrobot 分支。")
        found = {}
        with (branch / "logs/run.log").open() as handle:
            for line in handle:
                match = re.fullmatch(r"([0-9a-f]{64})\s+(.+)", line.rstrip("\r\n"))
                if match:
                    found.setdefault(Path(match[2]).name, set()).add(match[1])
        if any(found.get(name) != {digest} for name, digest in expected.items()):
            raise ValueError(f"{tool} 的运行输入指纹与当前 02 输入不一致：{branch / 'logs/run.log'}")
        paths.append(path)
    summary_path = prediction / "mirnatarget/results/SUMMARY.json"
    summary = json.loads(summary_path.read_text())
    if (summary.get("scoring_revision") != "alignment-columns-v1"
            or summary.get("unequal_alignment_width_rows") != 0):
        raise ValueError("MiRNATarget 不是已完成的配对列修复版；不读取旧归档结果")
    actual = {Path(name).name: digest for name, digest in summary.get("input_sha256", {}).items()}
    if actual != expected:
        raise ValueError("MiRNATarget SUMMARY 输入指纹不一致")
    raw = prediction / "tapir/results/hybrid.raw.txt"
    if not raw.is_file():
        raise ValueError(f"TAPIR 原始结构记录缺失，无法核对裁剪坐标：{raw}")
    return expected, paths + [raw, summary_path]


def normalize(hit, source, references):
    sequences, ids, genes = references
    qid, tid = hit["query_id"], hit["target_id"]
    if ("mature", qid) not in ids or ("transcripts", tid) not in ids:
        raise ValueError(f"结果编号不属于当前输入：{source}:{hit['source_line']} {qid}/{tid}")
    mid, transcript = ids["mature", qid][0], ids["transcripts", tid][0]
    if (hit.get("original_query_id", mid) != mid or hit.get("original_target_id", transcript) != transcript):
        raise ValueError(f"MiRNATarget 的原编号恢复与当前对照表不一致：{source}:{hit['source_line']}")
    mature, target = sequences["mature"][qid], sequences["transcripts"][tid]
    qa = hit["mirna_aln"].upper().replace("U", "T")
    ta = hit["target_aln"].upper().replace("U", "T")
    ungap = lambda value: value.replace("-", "").replace(" ", "")
    notes = hit.get("notes") or []
    reasons = [notes] if isinstance(notes, str) and notes else list(notes)
    start, end, strand = hit["start"], hit["end"], hit.get("strand", "+")
    target_sequence = ""
    if strand != "+":
        reasons.append("反向命中未归入当前转录方向靶位点")
    if not qa or len(qa) != len(ta):
        reasons.append("两条配对展示串为空或列宽不同")
    if not isinstance(start, int) or not isinstance(end, int) or not 1 <= start <= end <= len(target):
        reasons.append("靶位点坐标未确定或超出转录本")
    else:
        target_sequence = target[start - 1:end]
        if target_sequence != ungap(ta):
            reasons.append("配对靶序列与所报坐标处的转录本不一致")
    fragment = ungap(qa)[::-1]  # 统一展示为真实 miRNA 的 3′→5′，反序即输入方向。
    ms, me = hit.get("mature_start"), hit.get("mature_end")
    if ms is None or me is None:
        locations = [m.start() for m in re.finditer(f"(?={re.escape(fragment)})", mature)] if fragment else []
        ms, me = (locations[0] + 1, locations[0] + len(fragment)) if len(locations) == 1 else (None, None)
    if not isinstance(ms, int) or not isinstance(me, int) or not 1 <= ms <= me <= len(mature) or mature[ms - 1:me] != fragment:
        reasons.append("miRNA 展示串不能唯一对应输入成熟序列")
    if not math.isfinite(float(hit["score"])):
        raise ValueError(f"原分数不是有限数值：{source}:{hit['source_line']}")
    coordinate_status = "REVIEW" if reasons else "VERIFIED"
    non_acgt = sum(base not in "ACGT" for base in ungap(ta))
    if non_acgt:
        reasons.append("靶序列含非ACGT碱基，不作为已核验软件支持")
    known = {"tool", "query_id", "target_id", "start", "end", "score", "mirna_aln", "target_aln",
             "source_line", "raw_start", "raw_end", "notes", "strand", "mature_start", "mature_end"}
    details = {key: value for key, value in hit.items() if key not in known}
    return dict(tool=hit["tool"], mature_id=mid, transcript_id=transcript,
                gene_id=genes[transcript][0], gene_mapping=genes[transcript][1], strand=strand,
                target_start=start if start is not None else "", target_end=end if end is not None else "",
                mature_start=ms if ms is not None else "", mature_end=me if me is not None else "",
                raw_score=hit["score"], coordinate_status=coordinate_status,
                support_eligible="NO" if reasons else "YES", target_non_acgt_nt=non_acgt,
                review_reason="; ".join(dict.fromkeys(reasons)), mature_sequence=mature,
                target_sequence=target_sequence, mirna_aln_3to5=qa, target_aln_5to3=ta,
                source_file=str(source), source_line=hit["source_line"],
                raw_start=hit.get("raw_start", ""), raw_end=hit.get("raw_end", ""),
                details_json=json.dumps(details, ensure_ascii=False, separators=(",", ":")))


def run(root):
    module = root / "modules/_09_tier12_20261119"
    prediction, out = module / "02_predict", module / "03_integrate/results"
    fingerprints, sources = preflight(prediction)
    sources += [prediction / "inputs/id_map.tsv", prediction / "inputs/sequences/mature.fa",
                prediction / "inputs/sequences/transcripts.fa", module / "01_prepare_inputs/results/sequences/mature.fa",
                module / "01_prepare_inputs/results/sequences/transcripts.fa",
                module / "01_prepare_inputs/results/tables/transcript_gene_map.tsv"]
    before = {str(path): (path.stat().st_size, path.stat().st_mtime_ns) for path in sources}
    references = inputs(root)
    (out / "complete.done").unlink(missing_ok=True)
    evidence = out / "evidence"
    evidence.mkdir(parents=True, exist_ok=True)
    counts = {tool: Counter() for tool in TOOLS}
    names = ("predictions.tsv", "review.tsv")
    with (evidence / "predictions.tsv.partial").open("w", newline="") as all_handle, \
         (evidence / "review.tsv.partial").open("w", newline="") as review_handle:
        writers = [csv.DictWriter(handle, FIELDS, delimiter="\t", lineterminator="\n") for handle in (all_handle, review_handle)]
        for writer in writers:
            writer.writeheader()
        for tool, (folder, name) in TOOLS.items():
            source = prediction / folder / "results" / name
            records = read_tapir(source, prediction / "tapir/results/hybrid.raw.txt") if tool == "TAPIR" else READERS[tool](source)
            for hit in records:
                row = normalize(hit, source, references)
                writers[0].writerow(row)
                counts[tool]["records"] += 1
                counts[tool][row["coordinate_status"]] += 1
                counts[tool]["eligible"] += row["support_eligible"] == "YES"
                if row["support_eligible"] == "NO":
                    writers[1].writerow(row)
            print(f"01 {tool}：{counts[tool]['records']} 条记录，{counts[tool]['eligible']} 条可统计支持", flush=True)
    scored = json.loads((prediction / "mirnatarget/results/SUMMARY.json").read_text())
    expected_counts = {"mature_count": len(references[0]["mature"]),
                       "processed_queries": len(references[0]["mature"]),
                       "transcript_count": len(references[0]["transcripts"]),
                       "accepted_targets": counts["MiRNATarget"]["records"]}
    if any(scored.get(name) != count for name, count in expected_counts.items()):
        raise ValueError("MiRNATarget SUMMARY 的输入/查询/通过记录数不符，可能不是完整同一轮结果")
    if before != {str(path): (path.stat().st_size, path.stat().st_mtime_ns) for path in sources}:
        raise ValueError("读取期间预测结果发生变化；不要同时运行 02 和 03")
    # 普通来源保存内容指纹；巨大的 TAPIR 引擎文件已在解析时单遍回查，另存大小/时间。
    large_raw = prediction / "tapir/results/hybrid.raw.txt"
    source_hashes = {str(path): sha256(path) for path in sources if path != large_raw}
    for name, relative in (("mature.fa", "sequences/mature.fa"),
                           ("transcripts.fa", "sequences/transcripts.fa"), ("id_map.tsv", "id_map.tsv")):
        if source_hashes[str(prediction / "inputs" / relative)] != fingerprints[name]:
            raise ValueError("读取期间 02 输入发生变化；不要同时运行 02 和 03")
    for name in names:
        (evidence / (name + ".partial")).replace(evidence / name)
    manifest = dict(input_sha256=fingerprints, source_files=before, source_sha256=source_hashes, counts=counts,
                    mature_count=len(references[0]["mature"]), transcript_count=len(references[0]["transcripts"]),
                    predictions_sha256=sha256(evidence / "predictions.tsv"))
    (out / "normalization.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-dir", type=Path, default=ROOT)
    args = parser.parse_args()
    try:
        run(args.project_dir.resolve())
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"09/03 来源标准化停止：{error}\n")
