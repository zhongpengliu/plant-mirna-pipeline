#!/usr/bin/env python3
"""逐库运行固定PAREsnip2；独立精确比对生成真实峰谱，并核对官方切割点丰度。"""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))
from project import settings
from run_config import effective_compute_resources, paresnip2_heap_gb, java_tool_options
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from paresnip2_install import verify as verify_installation
from tool_identity import (
    capture_execution_identity,
    finalize_if_stable,
)
from current_inputs import load_input_contract, validate_input_contract

# 官方loadConfig按行序读取，不能任意重排；源码/分发包另由00固定校验。
PARAMETERS = (
    ("use_transcriptome", "true"), ("use_genome_gff", "false"), ("include_UTR", "true"),
    ("align_sRNAs", "false"), ("use_conservation_filter", "false"),
    ("use_mfe_filter", "true"), ("mfe_filter_cutoff", "0.7"),
    ("use_p_value", "true"), ("p_value_cutoff", "0.05"), ("filter_low_complexity_seqs", "false"),
    ("category_0", "true"), ("category_1", "true"), ("category_2", "true"),
    ("category_3", "true"), ("category_4", "false"), ("number_of_threads", None),
    ("min_sRNA_abundance", "1"), ("min_sRNA_length", None), ("max_sRNA_length", None),
    ("min_fragment_length", None), ("max_fragment_length", None))
HEADERS = ("Record ID", "Short Read ID", "Gene ID", "Category", "Cleavage Position",
           "Fragment Abundance", "Weighted Fragment Abundance", "Normalized Fragment Abundance",
           "Short Read Abundance", "Normalized Short Read Abundance", "Duplex", "Alignment Score",
           "Duplex MFE", "Perfect MFE", "MFE Ratio", "p-value")


def sha256(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def rows(path):
    with Path(path).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f"TSV表头为空或重复：{path}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"TSV列数不一致：{path}")
            yield row


def fasta(path):
    name, parts = None, []
    with Path(path).open() as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].strip(), []
            elif line.strip():
                if name is None:
                    raise ValueError(f"FASTA缺少标题：{path}")
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


def execute(args, log, environment=None):
    print(f"运行：{shlex.join(map(str, args))}\n日志：{log}", flush=True)
    with log.open("w") as handle:
        handle.write(shlex.join(map(str, args)) + "\n")
        handle.flush()
        subprocess.run(args, stdout=handle, stderr=subprocess.STDOUT, env=environment, check=True)


def fragment_lengths(library):
    """02已测得的保留读段范围；校验格式和顺序，不设置人为的最长读段阈值。"""
    minimum, maximum = int(library["min_length_nt"]), int(library["max_length_nt"])
    if not 16 <= minimum <= maximum:
        raise ValueError("降解片段长度范围无效：需满足16 ≤ 实测最短长度 ≤ 实测最长长度")
    return minimum, maximum


def parameters(path, library, mature, threads):
    # 固定官方19–24允许范围：该旧版RuleSet的日志遍历假定24位；设max=21会越界。
    # 输入目录每条序列保持原样；实际有范围外序列时明确停止，不偷偷过滤。
    if not 19 <= int(mature["min_length_nt"]) <= int(mature["max_length_nt"]) <= 24:
        raise ValueError("固定PAREsnip2主线支持19–24nt成熟序列；本次目录有范围外序列，未静默过滤")
    minimum, maximum = fragment_lengths(library)
    values = dict(number_of_threads=threads, min_sRNA_length=19,
        max_sRNA_length=24, min_fragment_length=minimum, max_fragment_length=maximum)
    path.write_text("".join(f"{key}={default if default is not None else values[key]}\n" for key, default in PARAMETERS))


def prepare_tags(source, target):
    """只为独立峰图比对折叠，官方评分始终读取逐read冗余FASTA。"""
    counts = Counter(sequence for _, sequence in fasta(source))
    if not counts:
        raise ValueError(f"降解FASTA为空：{source}")
    with target.open("w") as handle:
        for index, (sequence, abundance) in enumerate(counts.items(), 1):
            handle.write(f">tag{index}_x{abundance}\n{sequence}\n")
    return sum(counts.values()), len(counts)


def peaks_from_bowtie(alignment, transcript_lengths, output):
    """Bowtie-v0-a正向全长精确比对；每read给每命中位点贡献真实次数，权重除以命中数。"""
    hit_counts = Counter()
    with alignment.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 8 or fields[1] != "+" or fields[2] not in transcript_lengths or fields[7]:
                raise ValueError(f"非预期的正向无错配Bowtie记录：{alignment}")
            if not re.fullmatch(r"tag[1-9][0-9]*_x[1-9][0-9]*", fields[0]):
                raise ValueError("峰图诊断read编号或真实丰度丢失")
            start, width = int(fields[3]), len(fields[4])
            if not 0 <= start <= transcript_lengths[fields[2]] - width:
                raise ValueError("峰图比对位置越界")
            hit_counts[fields[0]] += 1
    peaks = defaultdict(lambda: [0, 0.0])
    with alignment.open() as handle:
        for line in handle:
            name, _, transcript, start, *_ = line.rstrip("\n").split("\t")
            abundance = int(name.rsplit("_x", 1)[1])
            value = peaks[transcript, int(start) + 1]
            value[0] += abundance
            value[1] += abundance / hit_counts[name]
    with output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("transcript_id", "position", "raw_abundance", "weighted_abundance"))
        for (transcript, position), (raw, weighted) in sorted(peaks.items()):
            writer.writerow((transcript, position, raw, format(weighted, ".12g")))
    return peaks, sum(int(name.rsplit("_x", 1)[1]) for name in hit_counts)


def check_csv(path, peaks, mature_ids, transcripts):
    """官方程序可能捕获内部异常后仍返回0；同时核对列、编号、坐标和真实峰。"""
    count, seen = 0, set()
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, strict=True)
        if tuple(reader.fieldnames or ()) != HEADERS:
            raise ValueError(f"官方CSV缺少预期列（可能未完成）：{path}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"官方CSV字段损坏：{path}")
            record_id = row["Record ID"].strip()
            if not record_id or record_id in seen:
                raise ValueError(f"官方CSV Record ID为空或重复：{path}")
            seen.add(record_id)
            mature = re.sub(r"\s*\(\d+\)\s*$", "", row["Short Read ID"].strip().lstrip(">"))
            transcript = row["Gene ID"].strip().lstrip(">").split()[0]
            position = int(row["Cleavage Position"])
            if mature not in mature_ids or transcript not in transcripts or not 1 <= position <= transcripts[transcript]:
                raise ValueError(f"官方结果编号或坐标不一致：{path}，{row['Record ID']}")
            numbers = {key: float(row[key]) for key in HEADERS if key not in
                       ("Record ID", "Short Read ID", "Gene ID", "Duplex")}
            if (not all(math.isfinite(value) for value in numbers.values())
                    or numbers["Fragment Abundance"] <= 0 or not numbers["Fragment Abundance"].is_integer()
                    or not 0 <= numbers["p-value"] <= 1 or numbers["MFE Ratio"] < 0):
                raise ValueError(f"官方CSV包含无效数值：{path}，{record_id}")
            raw = peaks.get((transcript, position), (0, 0))[0]
            if float(row["Fragment Abundance"]) != raw:
                raise ValueError(f"官方切割点丰度与同轮全长精确比对不一致：{transcript}:{position}，官方{row['Fragment Abundance']}，峰图{raw}")
            if int(row["Category"]) not in range(4) or float(row["MFE Ratio"]) < 0.7 or float(row["p-value"]) > 0.05:
                raise ValueError(f"官方输出与保存的主线规则不一致：{path}")
            count += 1
    return count


def run(prepared, output, config):
    if output.exists() and any(output.iterdir()):
        raise ValueError(f"输出非空，未覆盖：{output}")
    if not (prepared / "complete.done").is_file():
        raise ValueError(f"请先完成02：{prepared}")
    manifest = json.loads((prepared / "sources.json").read_text())
    contract = load_input_contract(require_exists=False)
    validate_input_contract(
        contract,
        mature_count=manifest.get("references", {}).get("mature", {}).get("exported_count"),
        transcript_count=manifest.get("references", {}).get("transcript", {}).get("exported_count"),
        prepared_manifest=manifest,
    )
    if not manifest.get("source_sha256") or not manifest.get("output_sha256"):
        raise ValueError("02缺少来源或输出哈希，请使用当前02入口重新准备输入")
    sources = {str(prepared / "sources.json"): sha256(prepared / "sources.json")}
    for name, expected in {**manifest.get("source_sha256", {}), **manifest.get("output_sha256", {})}.items():
        if sha256(name) != expected:
            raise ValueError(f"02来源或输出已变化：{name}")
        sources[name] = expected
    libraries = list(rows(prepared / "tables/samples.tsv"))
    if not libraries:
        raise ValueError("02没有降解文库")
    submitted_lengths = {row["sample"]: dict(zip(("min_nt", "max_nt"), fragment_lengths(row))) for row in libraries}
    mature_file, transcript_file = prepared / "sequences/mature.fa", prepared / "sequences/transcripts.fa"
    mature_ids = {name for name, _ in fasta(mature_file)}
    transcripts = {name: len(seq) for name, seq in fasta(transcript_file)}
    for path in (prepared / "tables/id_map.tsv", prepared / "tables/samples.tsv", mature_file, transcript_file):
        sources[str(path)] = sha256(path)
    for library in libraries:
        sources[library["degradome_fasta"]] = sha256(library["degradome_fasta"])
    install_path = Path(config["MIRNA_SHARED_ROOT"]) / "metadata/paresnip2.install.json"
    installation = json.loads(install_path.read_text())
    jar = Path(installation["jar_path"])
    if sha256(jar) != installation["jar_sha256"]:
        raise ValueError("公共PAREsnip2程序与安装记录不一致，请通过00正常安装入口检查")
    rules = Path(installation["rules_path"])
    if sha256(rules) != installation["rules_sha256"]:
        raise ValueError("公共Allen规则与安装记录不一致，请通过00正常安装入口检查")
    resources = effective_compute_resources(config, environ=os.environ, require_allocation=True)
    threads = resources.threads
    memory = resources.memory_gb
    heap = resources.heap_gb
    if heap != paresnip2_heap_gb(memory) or resources.java_tool_options != java_tool_options(heap):
        raise ValueError("堆公式与资源契约不一致")
    for command in ("paresnip2", "bowtie", "bowtie-build"):
        if shutil.which(command) is None:
            raise ValueError(f"缺少{command}；请在00安装mirna-degradome，不在分析时安装")
    # 只读核验安装完整性；安装自检用过的读长不作为正式数据的准入上限。
    wrapper_path = Path(shutil.which("paresnip2"))
    verify_installation(Path(config["MIRNA_SHARED_ROOT"]), wrapper_path.parent.parent)
    input_paths = {
        "02_sources": prepared / "sources.json",
        "mature": mature_file,
        "transcripts": transcript_file,
        "id_map": prepared / "tables/id_map.tsv",
        "samples": prepared / "tables/samples.tsv",
    }
    for library in libraries:
        input_paths["degradome_" + library["sample"]] = library["degradome_fasta"]
    identity = capture_execution_identity(
        installation, wrapper_path, input_paths, install_json=install_path
    )
    sources[str(install_path)] = identity["install_record"]["sha256"]
    sources[str(jar)] = identity["core"]["jar"]["sha256"]
    sources[str(rules)] = identity["core"]["rules"]["sha256"]
    for label in ("rnaplex", "patman", "probe_report"):
        sources[installation[label + "_path"]] = identity["core"][label]["sha256"]
    # 记录当前入口的真实哈希，不要把首次安装 wrapper_sha256 套到当前 PATH 上的入口。
    sources[str(Path(identity["entry"]["wrapper"]["resolved"]))] = identity["entry"]["wrapper"]["sha256"]
    output.mkdir(parents=True, exist_ok=True)
    logs, work = output / "logs", output / "work"
    logs.mkdir()
    work.mkdir()
    index = work / "transcripts"
    execute(["bowtie-build", "--threads", str(threads), str(transcript_file), str(index)], logs / "bowtie_build.log")
    summary, commands = [], []
    print(f"PAREsnip2逐库运行：每库{threads}线程，JVM堆上限{heap}GiB；剩余预算留给原生程序和系统。", flush=True)
    environment = dict(os.environ, JAVA_TOOL_OPTIONS=resources.java_tool_options)
    for library in libraries:
        sample = library["sample"]
        dest, scratch = output / sample, work / sample
        dest.mkdir()
        scratch.mkdir()
        parameter_file = scratch / "parameters.txt"
        parameters(parameter_file, library, manifest["references"]["mature"], threads)
        lengths = submitted_lengths[sample]
        print(f"PAREsnip2：{sample}；实测降解片段{lengths['min_nt']}–{lengths['max_nt']}nt，序列原样提交。", flush=True)
        official_out = scratch / "official"
        official_out.mkdir()
        command = ["paresnip2", "-parameters", str(parameter_file), "-targeting_rules", str(rules), "-srna_files", str(mature_file),
                   "-pare_files", library["degradome_fasta"], "-reference", str(transcript_file), "-output_dir", str(official_out)]
        # 显式提交随固定官方分发附带的Allen文件，结果中保存同一份规则。
        library_env = dict(environment, PARESNIP2_WORKDIR=str(scratch / "runtime"))
        for variable in ("_JAVA_OPTIONS", "JDK_JAVA_OPTIONS"):
            library_env.pop(variable, None)
        execute(command, logs / f"{sample}.paresnip2.log", library_env)
        messages = (logs / f"{sample}.paresnip2.log").read_text(errors="replace")
        if re.search(r"Exception|OutOfMemoryError|NoClassDefFoundError|Something went wrong|\bSEVERE\b", messages):
            raise ValueError(f"{sample}引擎日志含内部运行错误，即使退出码为0也不能当作完成")
        csv_files = list(official_out.glob("*.csv"))
        if len(csv_files) != 1:
            raise ValueError(f"{sample}官方结果CSV数量不是1，请看日志：{csv_files}")
        shutil.copy2(csv_files[0], dest / "results.csv")
        shutil.copy2(parameter_file, dest / "parameters.txt")
        shutil.copy2(rules, dest / "allen_rules.cfg")
        (dest / "rules.json").write_text(json.dumps(dict(ruleset="Allen", source="pinned official default", jar_sha256=installation["jar_sha256"],
            category="0-3", mfe_ratio_min=0.7, p_value_max=0.05, p_value_is_fdr=False, min_srna_abundance=1,
            catalog_abundance_is_expression=False), indent=2) + "\n")
        tags = scratch / "plot_tags.nr.fa"
        total, unique = prepare_tags(Path(library["degradome_fasta"]), tags)
        if total != int(library["retained_reads"]):
            raise ValueError(f"{sample}保留read总量不守恒")
        alignments = scratch / "plot_tags.bwt"
        execute(["bowtie", "-f", "-v", "0", "-a", "--norc", "-p", str(threads), str(index), str(tags), str(alignments)],
                logs / f"{sample}.bowtie.log")
        peaks, mapped = peaks_from_bowtie(alignments, transcripts, dest / "peaks.tsv")
        hits = check_csv(dest / "results.csv", peaks, mature_ids, transcripts)
        summary.append(dict(sample=sample, condition=library["condition"], srna_group=library["srna_group"],
            retained_reads=total, unique_sequences=unique, mapped_reads=mapped, scored_relationships=hits,
            umi_status=library["umi_status"], adapter_review=library["adapter_review"], library_structure_status="UNCONFIRMED"))
        commands.append(dict(sample=sample, command=command, threads=threads, java_heap_gib=heap))
    def write_payload(after_identity):
        with (output / "summary.tsv").open("w", newline="") as handle:
            writer = csv.DictWriter(handle, tuple(summary[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(summary)
        (output / "sources.json").write_text(json.dumps(dict(
            source_sha256=sources, commands=commands, installation=installation,
            submitted_fragment_lengths=submitted_lengths,
            execution_identity=after_identity,
            compute_resources=dict(
                threads=threads, memory_gb=memory, heap_gb=heap,
                java_tool_options=resources.java_tool_options, source=resources.source,
            ),
            preliminary=True,
            note="建库5′结构和UMI未知；三条件独立分析；目录中成熟序列次数不代表表达量",
        ), ensure_ascii=False, indent=2) + "\n")

    def write_complete():
        (output / "complete.done").write_text("paresnip2_scoring_and_peaks_checked\n")

    try:
        finalize_if_stable(output, identity, write_complete, write_payload)
    except ValueError as exc:
        raise ValueError("评分过程中输入、核心工具、规则或当前环境入口变化，未标记完成：%s" % exc)
    print(f"03 完成：{len(libraries)}库；输出：{output}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepared-dir", type=Path, default=Path(__file__).resolve().parents[1] / "02_prepare_inputs/results")
    parser.add_argument("--outdir", type=Path, default=Path(__file__).resolve().parent / "results")
    args = parser.parse_args()
    try:
        run(args.prepared_dir.resolve(), args.outdir.resolve(), settings(ROOT))
    except (OSError, ValueError, KeyError, TypeError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"10/03评分停止（未标记完成）：{error}\n")


if __name__ == "__main__":
    main()
