#!/usr/bin/env python3
"""为 PAREsnip2 准备成熟序列、转录本及逐条冗余的降解 FASTA；不运行预测。"""

import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[3]
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from current_inputs import MODULE_DIR, CURRENT_09_PREPARE
SAMPLE_FIELDS = ("sample", "condition", "srna_group", "fastq", "adapter_3p", "umi")
SAFE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*\Z")
MINIMUM_READ_LENGTH = 16


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def table(path, required):
    if not path.is_file():
        raise ValueError(f"缺少输入：{path}")
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or not set(required) <= set(fields):
            raise ValueError(f"表头缺列或重复：{path}；需要 {', '.join(required)}")
        rows = list(reader)
    if not rows or any(None in row or None in row.values() for row in rows):
        raise ValueError(f"表为空或列数不一致：{path}")
    return fields, rows


def write_table(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def fasta(path):
    """逐条读取完整 FASTA；编号不截断，禁止空白及重复编号。"""
    seen, name, pieces = set(), None, []
    with path.open(encoding="ascii") as handle:
        for line in handle:
            value = line.strip()
            if not value:
                continue
            if value.startswith(">"):
                if name is not None:
                    yield name, "".join(pieces).upper().replace("U", "T")
                name, pieces = value[1:], []
                if not name or any(c.isspace() for c in name) or name in seen:
                    raise ValueError(f"FASTA 编号为空、含空白或重复：{path}，{name}")
                seen.add(name)
            elif name is None:
                raise ValueError(f"FASTA 序列缺少标题：{path}")
            else:
                pieces.append(value)
    if name is not None:
        yield name, "".join(pieces).upper().replace("U", "T")


def fastq(path):
    """严格四行格式；不裁剪、反向互补或按相同序列去重。"""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="ascii") as handle:
        number = 0
        while True:
            header = handle.readline()
            if not header:
                return
            sequence, plus, quality = (handle.readline() for _ in range(3))
            number += 1
            sequence, quality = sequence.rstrip("\r\n"), quality.rstrip("\r\n")
            if (not header.startswith("@") or not header[1:].strip() or not plus.startswith("+")
                    or not sequence or not quality or len(sequence) != len(quality)
                    or any(c.isspace() for c in sequence)
                    or any(not 33 <= ord(c) <= 126 for c in quality)):
                raise ValueError(f"FASTQ 第 {number} 条记录损坏（标题、四行或序列/质量长度）：{path}")
            yield sequence.upper()


def libraries(preprocess, sample_path):
    marker = preprocess / "complete.done"
    if not marker.is_file() or marker.read_text().strip() != "fastqc_fastp_fastqc_preprocessing_only":
        raise ValueError(f"需要第 01 步 FastQC→fastp→FastQC 完成记录：{marker}")
    manifest = preprocess / "sources.json"
    if not manifest.is_file():
        raise ValueError(f"缺少第 01 步来源记录：{manifest}")
    json.loads(manifest.read_text())
    _, active = table(sample_path, SAMPLE_FIELDS)
    _, recorded = table(preprocess / "tables/samples.tsv", SAMPLE_FIELDS)
    _, summaries = table(preprocess / "tables/summary.tsv",
                         ("sample", "condition", "srna_group", "umi_status", "clean_fastq", "clean_reads"))

    def index(rows, path):
        indexed = {row["sample"]: row for row in rows}
        if len(indexed) != len(rows):
            raise ValueError(f"样本编号重复：{path}")
        return indexed

    previous = index(recorded, preprocess / "tables/samples.tsv")
    summaries = index(summaries, preprocess / "tables/summary.tsv")
    current = index(active, sample_path)
    if set(current) != set(previous) or set(current) != set(summaries):
        raise ValueError("当前样本表与第 01 步的样本集合不同；请使用同一轮输入")
    result = []
    for row in active:
        sample, summary = row["sample"], summaries[row["sample"]]
        if any(not SAFE_ID.fullmatch(row[field]) for field in ("sample", "condition", "srna_group")):
            raise ValueError(f"样本/条件/小 RNA 分组编号含不支持的字符：{sample}")
        if any(row[field] != previous[sample][field] for field in SAMPLE_FIELDS):
            raise ValueError(f"当前样本表与第 01 步登记信息不同：{sample}")
        if (any(summary[field] != row[field] for field in ("condition", "srna_group"))
                or summary["umi_status"] != row["umi"] or row["umi"] not in {"UNKNOWN", "NONE"}):
            raise ValueError(f"第 01 步样本条件或 UMI 状态不一致：{sample}")
        if summary.get("adapter_qc_status", "PASS") != "PASS":
            raise ValueError(f"{sample} 接头复查未通过；先处理 10/01 报告")
        if summary.get("deduplicated", "NO") != "NO" or summary.get("umi_extracted", "NO") != "NO":
            raise ValueError(f"本流程需要保留真实 reads 次数、未经本流程 UMI 提取的数据：{sample}")
        source = Path(summary["clean_fastq"])
        if not source.is_absolute() or not source.is_file() or not source.stat().st_size:
            raise ValueError(f"清洁 FASTQ 缺少、为空或不是绝对路径：{source}")
        try:
            count = int(summary["clean_reads"])
        except ValueError:
            raise ValueError(f"第 01 步 clean_reads 不是整数：{sample}") from None
        if count <= 0:
            raise ValueError(f"第 01 步没有可用 reads：{sample}")
        result.append({**summary, "clean_fastq": str(source.resolve()), "expected_reads": count})
    return result


def prepare_references(reference, output):
    """成熟序列按完整序列去重；转录本保留每个异构体和原始长度。"""
    paths = [reference / "sequences/mature.fa", reference / "sequences/transcripts.fa",
             reference / "tables/transcript_gene_map.tsv"]
    for path in paths:
        if not path.is_file() or not path.stat().st_size:
            raise ValueError(f"缺少模块 09/01 参考输入：{path}")
    gene_fields, genes = table(paths[2], ("transcript_id", "gene_id"))
    gene_by_id = {row["transcript_id"]: row for row in genes}
    if len(gene_by_id) != len(genes):
        raise ValueError(f"转录本—基因对应表编号重复：{paths[2]}")
    sequences, tables = output / "sequences", output / "tables"
    metadata, transcript_ids = {}, set()
    with (tables / "id_map.tsv").open("w", newline="") as map_handle, \
            (tables / "transcript_gene_map.tsv").open("w", newline="") as gene_handle:
        writer = csv.writer(map_handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("type", "tool_id", "original_id", "sequence"))
        gene_writer = csv.DictWriter(gene_handle, ["tool_id", *gene_fields], delimiter="\t", lineterminator="\n")
        gene_writer.writeheader()
        for kind, path, prefix, alphabet in (("mature", paths[0], "M", "ACGT"),
                                             ("transcript", paths[1], "T", "ACGTRYSWKMBDHVN")):
            count, original_count, minimum, maximum, ambiguous = 0, 0, None, 0, 0
            by_sequence = {}
            target = sequences / ("mature.fa" if kind == "mature" else "transcripts.fa")
            with target.open("w") as handle:
                for original, sequence in fasta(path):
                    original_count += 1
                    if not sequence or not set(sequence) <= set(alphabet):
                        raise ValueError(f"空序列或不支持的核酸字符：{path}，{original}")
                    tool_id = by_sequence.get(sequence) if kind == "mature" else None
                    if tool_id is None:
                        count += 1
                        tool_id = f"{prefix}{count:06d}"
                        handle.write(f">{tool_id}\n{sequence}\n")
                        if kind == "mature":
                            by_sequence[sequence] = tool_id
                    writer.writerow((kind, tool_id, original, sequence))
                    minimum, maximum = min(minimum or len(sequence), len(sequence)), max(maximum, len(sequence))
                    ambiguous += sum(base not in "ACGT" for base in sequence)
                    if kind == "transcript":
                        if original not in gene_by_id:
                            raise ValueError(f"转录本缺少基因对应记录：{original}")
                        transcript_ids.add(original)
                        gene_writer.writerow(dict(tool_id=tool_id, **gene_by_id[original]))
            if not count:
                raise ValueError(f"参考 FASTA 为空：{path}")
            metadata[kind] = dict(original_count=original_count, exported_count=count,
                                  min_length_nt=minimum, max_length_nt=maximum, non_acgt_nt=ambiguous)
    if transcript_ids != set(gene_by_id):
        raise ValueError("转录本 FASTA 与基因对应表的编号集合不同；请使用同一轮模块 09/01 结果")
    return metadata, paths


def prepare_library(row, output):
    """按行保留冗余读段：官方引擎按序列出现次数计数，不解释标题中的 xN。"""
    sample, source = row["sample"], Path(row["clean_fastq"])
    target = output / "sequences/degradome" / f"{sample}.fa"
    counts, lengths = Counter(total=0, retained=0, too_short=0, non_acgt=0), Counter()
    minimum, maximum = None, 0
    with target.open("w") as handle:
        for sequence in fastq(source):
            counts["total"] += 1
            # 分类互斥：含非 ACGT 优先；不会把一个 read 在两类中重复计数。
            reason = ("non_acgt" if not set(sequence) <= set("ACGT") else
                      "too_short" if len(sequence) < MINIMUM_READ_LENGTH else "retained")
            counts[reason] += 1
            lengths[len(sequence), reason] += 1
            if reason == "retained":
                handle.write(f">r{counts['retained']}\n{sequence}\n")
                minimum, maximum = min(minimum or len(sequence), len(sequence)), max(maximum, len(sequence))
    if counts["total"] != row["expected_reads"]:
        raise ValueError(f"{sample} FASTQ 实际 {counts['total']} 条，与第 01 步 {row['expected_reads']} 条不符")
    if not counts["retained"]:
        raise ValueError(f"{sample} 没有 >= {MINIMUM_READ_LENGTH} nt 的 ACGT 降解片段；请查看清洁 FASTQ")
    summary = dict(sample=sample, condition=row["condition"], srna_group=row["srna_group"],
                   umi_status=row["umi_status"], adapter_review=row.get("adapter_review", "REVIEW"),
                   adapter_mode=row.get("adapter_mode", "NOT_REPORTED"),
                   reported_adapter=row.get("reported_adapter", "NOT_REPORTED"),
                   umi_extracted="NO", deduplicated="NO",
                   degradome_fasta=str(target), input_reads=counts["total"], retained_reads=counts["retained"],
                   excluded_reads=counts["too_short"] + counts["non_acgt"],
                   min_length_nt=minimum, max_length_nt=maximum)
    statistics = dict(sample=sample, **counts)
    distribution = [dict(sample=sample, length_nt=length, disposition=reason, reads=count)
                    for (length, reason), count in sorted(lengths.items())]
    return summary, statistics, distribution, dict(sample=sample, path=str(source), sha256=sha256(source))


def prepare(preprocess, reference, samples, output, srna_samples=None):
    rows = libraries(preprocess, samples)
    srna_samples = (srna_samples or ROOT / "config/samples.tsv").resolve()
    _, srna_rows = table(srna_samples, ("sample", "group"))
    srna_groups = {row["group"] for row in srna_rows}
    unknown = {row["srna_group"] for row in rows} - srna_groups
    if unknown:
        raise ValueError(f"降解组 srna_group 未出现在小 RNA 样本表 {srna_samples}：{', '.join(sorted(unknown))}")
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError(f"已有本步输出，未覆盖；请使用空目录或 --outdir：{output}")
    for folder in (output / "sequences/degradome", output / "tables"):
        folder.mkdir(parents=True, exist_ok=True)
    references, reference_paths = prepare_references(reference, output)
    summaries, statistics, distributions, input_hashes = [], [], [], []
    for row in rows:
        print(f"02 准备降解组：{row['sample']}；保留每条真实 read，不裁剪 5′ 端或截短长 reads", flush=True)
        summary, count, lengths, provenance = prepare_library(row, output)
        summaries.append(summary)
        statistics.append(count)
        distributions.extend(lengths)
        input_hashes.append(provenance)
    write_table(output / "tables/samples.tsv", tuple(summaries[0]), summaries)
    write_table(output / "tables/read_statistics.tsv", tuple(statistics[0]), statistics)
    write_table(output / "tables/length_distribution.tsv",
                ("sample", "length_nt", "disposition", "reads"), distributions)
    source_files = [samples, srna_samples, preprocess / "complete.done", preprocess / "sources.json",
                    preprocess / "tables/samples.tsv", preprocess / "tables/summary.tsv", *reference_paths]
    all_inputs = [dict(path=str(path), sha256=sha256(path)) for path in source_files] + input_hashes
    output_files = sorted(path for directory in (output / "sequences", output / "tables")
                          for path in directory.rglob("*") if path.is_file())
    manifest = dict(preprocess_dir=str(preprocess), reference_dir=str(reference), samples_table=str(samples),
                    srna_samples_table=str(srna_samples), inputs=all_inputs,
                    source_sha256={item["path"]: item["sha256"] for item in all_inputs},
                    output_sha256={str(path): sha256(path) for path in output_files},
                    references=references, minimum_degradome_length_nt=MINIMUM_READ_LENGTH,
                    maximum_degradome_length_nt=max(row["max_length_nt"] for row in summaries),
                    abundance_policy="One FASTA record per retained FASTQ read; repeated sequences remain repeated",
                    umi_policy="UNKNOWN remains UNKNOWN; no UMI extraction or deduplication",
                    preliminary=True, limitation="建库结构及 UMI 尚未确认；后续结果按初步分析报告")
    (output / "sources.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n")
    message = (f"02 输入准备完成：{len(rows)} 份独立降解组；全部成熟序列 {references['mature']['exported_count']} 条；"
               f"转录本 {references['transcript']['exported_count']} 条。\n"
               f"保留 ACGT 且 >= {MINIMUM_READ_LENGTH} nt 的完整降解 reads；15 nt 及非 ACGT 在表中记录排除数量。\n"
               "相同降解序列逐条保留；没有依据 xN 标题重建或丢弃真实次数。\n"
               "建库结构及 UMI 尚未确认，后续结果标注为初步分析。\n")
    (output / "SUMMARY.txt").write_text(message)
    (output / "complete.done").write_text("paresnip2_inputs_prepared\n")
    print(message + f"输出：{output}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preprocess-dir", type=Path,
                        default=MODULE_DIR / "01_preprocess/results")
    parser.add_argument("--reference-dir", type=Path,
                        default=CURRENT_09_PREPARE)
    parser.add_argument("--samples", type=Path, default=ROOT / "config/degradome_samples.tsv")
    parser.add_argument("--srna-samples", type=Path, default=ROOT / "config/samples.tsv")
    parser.add_argument("--outdir", type=Path, default=Path(__file__).resolve().parent / "results")
    args = parser.parse_args()
    try:
        prepare(args.preprocess_dir.resolve(), args.reference_dir.resolve(), args.samples.resolve(),
                args.outdir.resolve(), args.srna_samples.resolve())
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"降解组输入准备停止（未标记完成）：{error}\n")


if __name__ == "__main__":
    main()
