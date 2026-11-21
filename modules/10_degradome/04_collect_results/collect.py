#!/usr/bin/env python3
"""整理 PAREsnip2 的官方结果；图中的背景来自同一评分输入的真实匹配峰。"""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import shutil

ROOT = Path(__file__).resolve().parents[3]
HEADERS = ("Record ID", "Short Read ID", "Gene ID", "Category", "Cleavage Position",
           "Fragment Abundance", "Weighted Fragment Abundance", "Normalized Fragment Abundance",
           "Short Read Abundance", "Normalized Short Read Abundance", "Duplex", "Alignment Score",
           "Duplex MFE", "Perfect MFE", "MFE Ratio", "p-value")
FIELDS = ("sample", "condition", "srna_group", "mature_id", "mature_sequence", "transcript_id",
          "gene_id", "cleavage_position", "category", "fragment_abundance",
          "weighted_fragment_abundance", "normalized_fragment_abundance", "alignment_score",
          "mfe_ratio", "p_value", "duplex", "record_id", "source_csv",
          "library_structure_status", "umi_status", "adapter_review", "decision", "decision_reason")


def table(path, required):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if not set(required) <= set(reader.fieldnames or ()):
            raise ValueError(f"表头缺少 {required}：{path}")
        result = list(reader)
    if any(None in row or any(value is None for value in row.values()) for row in result):
        raise ValueError(f"表格列数不一致：{path}")
    return result


def write_table(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def file_hash(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def number(value, field, *, integer=False, minimum=0):
    try:
        result = float(value)
    except (ValueError, TypeError) as exc:
        raise ValueError(f"{field} 不是数值：{value!r}") from exc
    if not math.isfinite(result) or (minimum is not None and result < minimum):
        raise ValueError(f"{field} 超出有效范围：{value!r}")
    if integer:
        if result != int(result):
            raise ValueError(f"{field} 必须为整数：{value!r}")
        return int(result)
    return result


def identifier(value):
    # 官方 SmallRNA.comment 可保留 FASTA 的 >，并带有 (丰度)；只去除这些格式信息。
    return re.sub(r"\s*\(\d+\)\s*$", "", value.strip().removeprefix(">"))


def read_maps(prepared):
    rows = table(prepared / "tables/id_map.tsv", ("type", "tool_id", "original_id", "sequence"))
    mature, transcripts = {}, {}
    for row in rows:
        kind, key = row["type"], row["tool_id"]
        if kind not in {"mature", "transcript", "transcripts"}:
            raise ValueError(f"id_map 中未知 type：{kind}")
        sequence = row["sequence"].upper().replace("U", "T")
        alphabet = "ACGT" if kind == "mature" else "ACGTRYSWKMBDHVN"
        if not key or not row["original_id"] or not sequence or any(base not in alphabet for base in sequence):
            raise ValueError(f"id_map 中编号/序列不完整：{key}")
        dest = mature if kind == "mature" else transcripts
        if key in dest and dest[key]["sequence"] != sequence:
            raise ValueError(f"同一内部编号出现不同序列：{key}")
        entry = dest.setdefault(key, dict(sequence=sequence, originals=[]))
        if row["original_id"] not in entry["originals"]:
            entry["originals"].append(row["original_id"])
    if not mature or not transcripts or any(len(x["originals"]) != 1 for x in transcripts.values()):
        raise ValueError("需至少一条成熟序列和转录本，且转录本内部编号必须一一对应")
    genes = {}
    gene_map = prepared / "tables/transcript_gene_map.tsv"
    if gene_map.is_file():
        for row in table(gene_map, ("transcript_id", "gene_id")):
            old = genes.setdefault(row["transcript_id"], row["gene_id"])
            if old != row["gene_id"]:
                raise ValueError(f"转录本对应多个基因：{row['transcript_id']}")
    return mature, transcripts, genes


def source_csv(folder):
    preferred = folder / "results.csv"
    if preferred.is_file():
        return preferred
    candidates = sorted(folder.glob("*.csv"))
    if len(candidates) != 1:
        raise ValueError(f"需一份明确的官方 CSV（建议 results.csv）：{folder}")
    return candidates[0]


def read_official(path, library, mature, transcripts, genes, copied_csv):
    evidence, sources, seen = [], [], set()
    # newline='' 让 csv 模块处理引号内的多行 Duplex，不能按物理行 split。
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream, strict=True)
        if tuple(reader.fieldnames or ()) != HEADERS:
            raise ValueError(f"PAREsnip2 官方 CSV 表头不符合已锁定的评分配置：{path}")
        for raw in reader:
            if None in raw or any(x is None for x in raw.values()):
                raise ValueError(f"CSV 列数异常：{path}，逻辑记录 {reader.line_num}")
            record = raw["Record ID"].strip()
            if not record or record in seen:
                raise ValueError(f"官方 CSV Record ID 为空或重复：{record}")
            seen.add(record)
            mid, tid = identifier(raw["Short Read ID"]), identifier(raw["Gene ID"])
            if mid not in mature or tid not in transcripts:
                raise ValueError(f"官方 CSV 编号未在本轮输入中登记：{mid} / {tid}")
            position = number(raw["Cleavage Position"], "Cleavage Position", integer=True, minimum=1)
            if position > len(transcripts[tid]["sequence"]):
                raise ValueError(f"切割坐标越界：{tid}:{position}")
            category = number(raw["Category"], "Category", integer=True)
            if category > 4:
                raise ValueError(f"未知 PAREsnip2 类别：{category}")
            mfe, pvalue = number(raw["MFE Ratio"], "MFE Ratio"), number(raw["p-value"], "p-value")
            if pvalue > 1:
                raise ValueError(f"p-value > 1：{record}")
            # 与本项目正式 Allen 运行配置一致；不因通过数量改变阈值。
            reasons = []
            if category == 4:
                reasons.append("category_not_0_to_3")
            if mfe < 0.7:
                reasons.append("mfe_ratio_below_0.7")
            if pvalue > 0.05:
                reasons.append("p_value_above_0.05")
            original_transcript = transcripts[tid]["originals"][0]
            row = dict(sample=library["sample"], condition=library["condition"], srna_group=library["srna_group"],
                       mature_id=";".join(mature[mid]["originals"]), mature_sequence=mature[mid]["sequence"],
                       transcript_id=original_transcript, gene_id=genes.get(original_transcript, ""),
                       cleavage_position=position, category=category,
                       fragment_abundance=number(raw["Fragment Abundance"], "Fragment Abundance", integer=True),
                       weighted_fragment_abundance=number(raw["Weighted Fragment Abundance"], "Weighted Fragment Abundance"),
                       normalized_fragment_abundance=number(raw["Normalized Fragment Abundance"], "Normalized Fragment Abundance"),
                       alignment_score=number(raw["Alignment Score"], "Alignment Score"), mfe_ratio=mfe, p_value=pvalue,
                       duplex=raw["Duplex"], record_id=record, source_csv=str(copied_csv),
                       library_structure_status=library.get("library_structure_status", "UNKNOWN"),
                       umi_status=library.get("umi_status", "UNKNOWN"), adapter_review=library.get("adapter_review", "UNKNOWN"),
                       decision="PASS" if not reasons else "EXCLUDED", decision_reason=";".join(reasons))
            # 目录 FASTA 的 Short Read Abundance=1 是提交格式，不当作 miRNA 表达量。
            number(raw["Short Read Abundance"], "Short Read Abundance", integer=True)
            number(raw["Normalized Short Read Abundance"], "Normalized Short Read Abundance")
            number(raw["Duplex MFE"], "Duplex MFE", minimum=None)
            number(raw["Perfect MFE"], "Perfect MFE", minimum=None)
            evidence.append(row)
            for original in mature[mid]["originals"]:
                sources.append(dict(sample=library["sample"], record_id=record, tool_mature_id=mid,
                                    mature_id=original, mature_sequence=row["mature_sequence"],
                                    tool_transcript_id=tid, transcript_id=original_transcript))
    return evidence, sources


def read_peaks(path, transcripts):
    result = defaultdict(dict)
    original_map = {v["originals"][0]: v for v in transcripts.values()}
    for row in table(path, ("transcript_id", "position", "raw_abundance", "weighted_abundance")):
        key = row["transcript_id"]
        entry = transcripts.get(key) or original_map.get(key)
        if entry is None:
            raise ValueError(f"峰表转录本未登记：{key}")
        original = entry["originals"][0]
        position = number(row["position"], "peak position", integer=True, minimum=1)
        if position > len(entry["sequence"]):
            raise ValueError(f"峰坐标越界：{key}:{position}")
        values = (number(row["raw_abundance"], "raw_abundance", integer=True),
                  number(row["weighted_abundance"], "weighted_abundance"))
        if position in result[original]:
            raise ValueError(f"峰表位置重复：{key}:{position}")
        result[original][position] = values
    return result


def deduplicate(rows):
    groups = defaultdict(list)
    for row in rows:
        if row["decision"] == "PASS":
            key = tuple(row[x] for x in ("sample", "mature_sequence", "transcript_id", "cleavage_position"))
            groups[key].append(row)
    result, provenance = [], []
    for index, key in enumerate(sorted(groups), 1):
        group = groups[key]
        # 同一个成熟序列/转录本/位置的重复官方记录只保留一条，原证据全部保留。
        best = min(group, key=lambda r: (r["alignment_score"], r["p_value"], -r["mfe_ratio"], r["record_id"]))
        row = dict(best, interaction_id=f"DG{index:07d}", evidence_count=len(group))
        row["mature_id"] = ";".join(sorted({x for r in group for x in r["mature_id"].split(";")}))
        result.append(row)
        provenance.extend(dict(interaction_id=row["interaction_id"], sample=r["sample"],
                               record_id=r["record_id"], source_csv=r["source_csv"]) for r in group)
    return result, provenance


def draw_plots(output, rows, peaks_by_sample, transcripts):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    lengths = {v["originals"][0]: len(v["sequence"]) for v in transcripts.values()}
    groups = defaultdict(list)
    for row in rows:
        groups[(row["sample"], row["transcript_id"])].append(row)
    index = []
    for serial, ((sample, transcript), relations) in enumerate(sorted(groups.items()), 1):
        peaks = peaks_by_sample[sample].get(transcript, {})
        for row in relations:
            observed = peaks.get(row["cleavage_position"])
            if observed is None or observed[0] != row["fragment_abundance"]:
                raise ValueError(f"官方切割丰度与同轮峰表不一致：{sample} {transcript}:{row['cleavage_position']}")
        positions = sorted(peaks)
        fig, ax = plt.subplots(figsize=(10, 4.7), layout="constrained")
        ax.vlines(positions, 0, [peaks[p][0] for p in positions], color="#94a3b8", linewidth=1.1)
        cut_sites = sorted({r["cleavage_position"] for r in relations})
        ax.scatter(cut_sites, [peaks[p][0] for p in cut_sites], s=28, color="#d97706", zorder=3,
                   label="PAREsnip2-supported cleavage")
        for position in cut_sites:
            ax.annotate(str(position), (position, peaks[position][0]), xytext=(0, 7), textcoords="offset points",
                        ha="center", fontsize=8, color="#92400e")
        ax.set(xlim=(0, lengths[transcript] + 1), ylim=(0, max(x[0] for x in peaks.values()) * 1.20 + 1),
               xlabel="Transcript position (nt; 1-based)", ylabel="Degradome 5' ends (raw read abundance)")
        ax.set_title(f"{sample} | {transcript}", loc="left", fontsize=11, wrap=True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(frameon=False, loc="upper right", fontsize=8)
        fig.text(0.01, -0.015, "Background: exact matches of the same scoring input. UMI/library structure may be unconfirmed.",
                 fontsize=7, color="#64748b")
        stem = f"Tplot_{serial:06d}"
        pdf, png = output / "plots" / f"{stem}.pdf", output / "plots" / f"{stem}.png"
        fig.savefig(pdf, bbox_inches="tight")
        fig.savefig(png, dpi=150, bbox_inches="tight")
        plt.close(fig)
        index.extend(dict(interaction_id=row["interaction_id"], sample=sample, mature_id=row["mature_id"],
                          transcript_id=transcript, cleavage_position=row["cleavage_position"],
                          pdf=str(pdf), png=str(png)) for row in relations)
    return index


def collect(prepared, scoring, output):
    if not (scoring / "complete.done").is_file():
        raise ValueError(f"03 评分尚未完整完成：{scoring}")
    if output.exists() and any(output.iterdir()):
        raise ValueError(f"已有04结果；请指定空的 --outdir：{output}")
    # 短编号每轮都会重新生成；必须核对03实际读取的文件，不能仅凭同名编号配对。
    scoring_sources = scoring / "sources.json"
    manifest = json.loads(scoring_sources.read_text())
    checksums = manifest.get("source_sha256", {})
    if not isinstance(checksums, dict):
        raise ValueError("03 来源记录的 source_sha256 应为文件—校验值字典")
    required = {str((prepared / "tables" / filename).resolve()) for filename in ("id_map.tsv", "samples.tsv")}
    resolved = {}
    for name, expected in checksums.items():
        source = Path(name)
        source = source if source.is_absolute() else ROOT / source
        if not source.is_file() or file_hash(source) != expected:
            raise ValueError(f"03 输入已变化或缺失，不能与本轮04混用：{source}")
        resolved[str(source.resolve())] = expected
    if not required <= resolved.keys():
        raise ValueError("03 来源记录未包含本轮02编号表和样本表，不能证明属于同一轮输入")
    mature, transcripts, genes = read_maps(prepared)
    libraries = table(prepared / "tables/samples.tsv", ("sample", "condition", "srna_group"))
    if not libraries or len({r["sample"] for r in libraries}) != len(libraries):
        raise ValueError("样本表为空或样本名重复")
    if any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", r["sample"]) for r in libraries):
        raise ValueError("样本名含不支持的路径字符")
    for folder in ("evidence/official", "tables", "final", "plots"):
        (output / folder).mkdir(parents=True, exist_ok=True)
    evidence, sources, peaks_by_sample, inputs = [], [], {}, {}
    for library in libraries:
        sample = library["sample"]
        folder = scoring / sample
        raw, peak_path = source_csv(folder), folder / "peaks.tsv"
        copied = output / "evidence/official" / f"{sample}.official_raw.csv"
        raw_hash, peak_hash = file_hash(raw), file_hash(peak_path)
        shutil.copyfile(raw, copied)
        parsed, mapping = read_official(raw, library, mature, transcripts, genes, copied)
        evidence.extend(parsed)
        sources.extend(mapping)
        peaks_by_sample[sample] = read_peaks(peak_path, transcripts)
        if file_hash(copied) != raw_hash or file_hash(raw) != raw_hash or file_hash(peak_path) != peak_hash:
            raise ValueError(f"读取期间03结果变化，请停止并行运行上游：{sample}")
        inputs[sample] = {"official_csv": str(raw), "official_csv_sha256": raw_hash,
                          "peaks": str(peak_path), "peaks_sha256": peak_hash}
    final, provenance = deduplicate(evidence)
    plots = draw_plots(output, final, peaks_by_sample, transcripts) if final else []
    write_table(output / "evidence/all_official_results.tsv", FIELDS, evidence)
    write_table(output / "tables/source_map.tsv", ("sample", "record_id", "tool_mature_id", "mature_id",
                "mature_sequence", "tool_transcript_id", "transcript_id"), sources)
    write_table(output / "tables/deduplication_map.tsv", ("interaction_id", "sample", "record_id", "source_csv"), provenance)
    write_table(output / "tables/excluded.tsv", FIELDS, (r for r in evidence if r["decision"] != "PASS"))
    write_table(output / "final/cleavage_sites.tsv", ("interaction_id", *FIELDS, "evidence_count"), final)
    write_table(output / "plots/index.tsv", ("interaction_id", "sample", "mature_id", "transcript_id",
                "cleavage_position", "pdf", "png"), plots)
    summary = dict(official_records=len(evidence), retained_unique_interactions=len(final),
                   excluded_records=sum(r["decision"] != "PASS" for r in evidence),
                   plots=len({r["pdf"] for r in plots}), libraries=len(libraries),
                   criteria="Allen run configuration: category 0-3, MFE ratio >= 0.7, p-value <= 0.05",
                   mature_abundance="Catalog input counts are not miRNA expression abundance",
                   library_structure_status="UNKNOWN unless explicitly confirmed upstream",
                   input_files=inputs)
    (output / "SUMMARY.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n")
    provenance_files = [prepared / "tables/id_map.tsv", prepared / "tables/samples.tsv",
                        scoring / "complete.done", scoring_sources]
    gene_map = prepared / "tables/transcript_gene_map.tsv"
    if gene_map.is_file():
        provenance_files.append(gene_map)
    for library in libraries:
        folder = scoring / library["sample"]
        provenance_files.extend((source_csv(folder), folder / "peaks.tsv"))
    provenance = dict(resolved)
    for path in provenance_files:
        provenance.setdefault(str(path.resolve()), file_hash(path))
    for sample in inputs.values():
        provenance[sample["official_csv"]] = sample["official_csv_sha256"]
        provenance[sample["peaks"]] = sample["peaks_sha256"]
    if any(not Path(name).is_file() or file_hash(Path(name)) != digest for name, digest in provenance.items()):
        raise ValueError("04执行期间输入变化，请停止并行运行上游后重新整理")
    (output / "sources.json").write_text(json.dumps({"source_sha256": provenance}, ensure_ascii=False, indent=2) + "\n")
    (output / "complete.done").write_text("official_results_restored_and_real_peaks_plotted\n")
    print(f"04 整理：{len(evidence)} 条官方记录 → {len(final)} 条唯一切割关系；{summary['plots']} 张真实峰谱图。")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    module = Path(__file__).resolve().parent.parent
    parser.add_argument("--prepared-dir", type=Path, default=module / "02_prepare_inputs/results")
    parser.add_argument("--scoring-dir", type=Path, default=module / "03_paresnip2/results")
    parser.add_argument("--outdir", type=Path, default=Path(__file__).resolve().parent / "results")
    args = parser.parse_args()
    try:
        collect(args.prepared_dir.resolve(), args.scoring_dir.resolve(), args.outdir.resolve())
    except (ValueError, OSError, csv.Error) as exc:
        parser.exit(1, f"04 停止：{exc}\n")


if __name__ == "__main__":
    main()
