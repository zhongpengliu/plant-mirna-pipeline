#!/usr/bin/env python3
"""FastQC 原始质控 → 读取接头证据 → fastp → FastQC 复查；保留 5′ 与重复 reads。"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import re
import shlex
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))
from project import SAFE_ID, read_rows, settings
from fastqc_evidence import needs_review, run_fastqc
from adapter_selection import identify, load_catalog, residuals

VERSION = "1.4.0"
FIELDS = ("sample", "condition", "srna_group", "fastq", "adapter_3p", "umi")


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def load_libraries(path):
    rows = read_rows(path, FIELDS)
    names, paths = set(), set()
    for row in rows:
        for field in ("sample", "condition", "srna_group"):
            if not SAFE_ID.fullmatch(row[field]):
                raise ValueError(f"{field} 需使用字母、数字、下划线、点或短横线：{row[field]}")
        source = Path(row["fastq"])
        if not source.is_absolute() or not source.is_file() or not source.stat().st_size:
            raise ValueError(f"FASTQ 必须为存在且非空的绝对路径：{source}")
        source = source.resolve()
        if row["sample"] in names or source in paths:
            raise ValueError(f"样本名或 FASTQ 重复登记：{row['sample']}")
        adapter, umi = row["adapter_3p"].upper(), row["umi"].upper()
        if (adapter not in {"AUTO", "NONE"} and not adapter.startswith("PROFILE:")
                and not re.fullmatch(r"[ACGT]{6,}", adapter)):
            raise ValueError(f"adapter_3p 填 AUTO、PROFILE:名称、NONE 或已确认的至少 6 nt 接头：{row['sample']}")
        if umi not in {"NONE", "UNKNOWN"}:
            raise ValueError(f"{row['sample']} 声明含 UMI；须先按建库结构实现提取，本步不擅自剪除")
        row.update(fastq=str(source), adapter_3p=adapter, umi=umi)
        names.add(row["sample"])
        paths.add(source)
    return rows


def allocation(threads, memory_gb, count):
    # 每库至多 16 个工作线程，通常另留 2 个辅助线程；4 GiB/库是调度估算。
    workers = min(16, max(1, threads - 2))
    jobs = max(1, min(count, threads // (workers + 2), memory_gb // 4))
    return workers, jobs


def command(row, output, workers):
    sample = row["sample"]
    args = ["fastp", "--in1", row["fastq"],
            "--out1", str(output / "clean_fastq" / f"{sample}.clean.partial.fq.gz"),
            "--html", str(output / "reports/fastp" / f"{sample}.fastp.partial.html"),
            "--json", str(output / "reports/fastp" / f"{sample}.fastp.partial.json"),
            "--thread", str(workers), "--qualified_quality_phred", "15",
            "--unqualified_percent_limit", "40", "--n_base_limit", "0",
            "--length_required", "15", "--disable_trim_poly_g", "--dont_overwrite"]
    # 接头已由前置选择阶段确定，正式剪切不再次自动选择。
    # 已确认接头时显式传入；两种模式均不主动修剪输入 read 的 5′ 端。
    # 不启用 --umi、--dedup、--cut_front/--cut_right/--cut_tail、--trim_front1 或 polyX。
    if row["selected_adapter"]:
        args += ["--adapter_sequence", row["selected_adapter"]]
    else:
        args += ["--disable_adapter_trimming"]
    return args


def run_library(row, output, logs, workers):
    sample = row["sample"]
    source = Path(row["fastq"])
    log = logs / f"{sample}.fastp.log"
    args = command(row, output, workers)
    print(f"fastp 开始：{sample}；UMI={row['umi']}（不提取、不去重）", flush=True)
    with log.open("w", encoding="utf-8") as handle:
        handle.write(shlex.join(args) + "\n")
        handle.flush()
        # 原始 gzip 已在 FastQC 阶段检查；此处不重复扫描一遍原文件。
        source_hash = sha256(source)
        subprocess.run(args, stdout=handle, stderr=subprocess.STDOUT, check=True)
    report = output / "reports/fastp" / f"{sample}.fastp.partial.json"
    data = json.loads(report.read_text())
    summary = data["summary"]
    before = summary["before_filtering"]["total_reads"]
    after = summary["after_filtering"]["total_reads"]
    counts = data["filtering_result"]
    # 当前命令不启用 correction；每条 read 只属于一个通过/失败类别。
    if (summary["fastp_version"] != VERSION or not summary["sequencing"].startswith("single end")
            or type(before) is not int or type(after) is not int or not 0 < after <= before
            or counts["passed_filter_reads"] != after
            or any(type(v) is not int or v < 0 for v in counts.values())
            or sum(counts.values()) != before):
        raise ValueError(f"{sample} 版本、非空输入/输出或 reads 总量核对失败；查看 {log}")
    clean = output / "clean_fastq" / f"{sample}.clean.partial.fq.gz"
    html = output / "reports/fastp" / f"{sample}.fastp.partial.html"
    if not clean.is_file() or not clean.stat().st_size or not html.is_file() or not html.stat().st_size:
        raise ValueError(f"{sample} fastp 输出不完整；查看 {log}")
    subprocess.run(["gzip", "-t", str(clean)], check=True)
    clean_path = clean.with_name(f"{sample}.clean.fq.gz")
    clean.replace(clean_path)
    report.replace(report.with_name(f"{sample}.fastp.json"))
    html.replace(html.with_name(f"{sample}.fastp.html"))
    adapter = data.get("adapter_cutting", {})
    messages = log.read_text()
    # 某些 fastp 运行不写 adapter_cutting；原始 stderr 仍可能明确报告“未检出”和 0。
    detected = adapter.get("read1_adapter_sequence")
    adapter_source = "JSON" if detected else "NOT_REPORTED"
    if not detected and re.search(r"(?m)^No adapter detected for read1\s*$", messages):
        detected, adapter_source = "NOT_DETECTED", "LOG"
    trimmed = adapter.get("adapter_trimmed_reads")
    count_source = "JSON" if trimmed is not None else "NOT_REPORTED"
    match = re.search(r"(?m)^reads with adapter trimmed:\s*(\d+)\s*$", messages)
    if trimmed is None and match:
        trimmed, count_source = int(match[1]), "LOG"
    result = dict(sample=sample, condition=row["condition"], srna_group=row["srna_group"],
                  input_reads=before, clean_reads=after, retained_percent=round(100 * after / before, 4),
                  adapter_mode=row["adapter_3p"], selected_adapter=row["selected_adapter"],
                  adapter_decision=row["adapter_decision"],
                  reported_adapter=detected or "NOT_REPORTED", adapter_sequence_source=adapter_source,
                  adapter_trimmed_reads=trimmed if trimmed is not None else "NOT_REPORTED",
                  adapter_count_source=count_source,
                  umi_status=row["umi"], umi_extracted="NO", deduplicated="NO",
                  clean_fastq=str(clean_path), fastp_version=VERSION)
    print(f"fastp 完成：{sample}；保留 {after}/{before}；接头见报告，不代表自动确认无 UMI", flush=True)
    return result, dict(sample=sample, fastq=str(source), fastq_sha256=source_hash, command=args)


def write_table(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def save_qc_tables(output, reports):
    """每个阶段结束立即保存证据；fastp 后续失败也可查看已完成的原始质控。"""
    adapters, overrep, modules = [], [], []
    for qc in reports:
        context = dict(sample=qc["sample"], stage=qc["stage"])
        adapters.extend(dict(**context, **item) for item in qc["adapters"])
        overrep.extend(dict(**context, **item) for item in qc["overrepresented"])
        modules.extend(dict(**context, module=name, status=data["status"].upper())
                       for name, data in qc["modules"].items())
    write_table(output / "tables/fastqc_adapters.tsv",
                ("sample", "stage", "adapter_name", "max_percent", "module_status"), adapters)
    write_table(output / "tables/fastqc_overrepresented.tsv",
                ("sample", "stage", "sequence", "count", "percentage", "possible_source"), overrep)
    write_table(output / "tables/fastqc_modules.tsv", ("sample", "stage", "module", "status"), modules)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=Path, default=ROOT / "config/degradome_samples.tsv")
    parser.add_argument("--outdir", type=Path, default=Path(__file__).resolve().parent / "results")
    args = parser.parse_args()
    config = settings(ROOT)
    table = args.samples.resolve()
    rows = load_libraries(table)
    catalog = load_catalog(ROOT / "config/degradome_adapters.tsv")
    output = args.outdir.resolve()
    if output.exists() and any(output.iterdir()):
        raise ValueError(f"已有本步输出，未覆盖；请保留后用 --outdir 指定独立结果目录：{output}")
    # 在生成分析文件前发现缺失依赖；不在分析脚本里安装/修改环境。
    version = subprocess.run(["fastp", "--version"], capture_output=True, text=True, check=True)
    if not re.search(r"fastp\s+" + re.escape(VERSION) + r"(?:\s|$)", version.stdout + version.stderr):
        raise ValueError(f"需 fastp={VERSION}；请按 setup.sh 补装到 mirna-qc，不重建环境")
    qc_version = subprocess.run(["fastqc", "--version"], capture_output=True, text=True, check=True)
    match = re.search(r"FastQC\s+v?(\d+\.\d+\.\d+)(?:\s|$)", qc_version.stdout + qc_version.stderr)
    if not match:
        raise ValueError("无法读取 FastQC 版本；请按 setup.sh 检查 mirna-qc 中的 fastqc")
    qc_version = match[1]
    workers, jobs = allocation(int(config["MIRNA_THREADS"]), int(config["MIRNA_MEMORY_GB"]), len(rows))
    logs = output / "logs"
    for folder in (output / "clean_fastq", output / "reports/fastp", output / "tables", logs):
        folder.mkdir(parents=True, exist_ok=True)
    md5_file = config.get("MIRNA_DEGRADOME_MD5_FILE", "")
    md5_hash = ""
    if md5_file:
        md5 = Path(md5_file)
        if not md5.is_absolute() or not md5.is_file():
            raise ValueError("MIRNA_DEGRADOME_MD5_FILE 必须是存在的绝对路径，未提供时留空")
        with (logs / "md5.log").open("w") as handle:
            subprocess.run(["md5sum", "-c", str(md5)], cwd=md5.parent,
                           stdout=handle, stderr=subprocess.STDOUT, check=True)
        md5_hash = sha256(md5)
    # 三个阶段之间有屏障：全部原始 FastQC 成功并解析后，才会启动任何 fastp。
    qc_jobs = min(len(rows), int(config["MIRNA_THREADS"]), max(1, int(config["MIRNA_MEMORY_GB"]) // 2))
    print(f"1/3 原始 FastQC：{qc_jobs} 库并行，每任务 1 线程；版本 {qc_version}", flush=True)
    with ThreadPoolExecutor(max_workers=qc_jobs) as pool:
        raw_qc = list(pool.map(lambda row: run_fastqc(row["sample"], row["fastq"], "raw", output, qc_version), rows))
    save_qc_tables(output, raw_qc)
    # 先完成每库选择；存在冲突时不启动任何正式全量剪切。
    with ThreadPoolExecutor(max_workers=qc_jobs) as pool:
        choices = list(pool.map(lambda pair: identify(pair[0], output, catalog, needs_review(pair[1])),
                                zip(rows, raw_qc)))
    blocked = []
    for row, choice in zip(rows, choices):
        row["selected_adapter"] = choice["sequence"]
        row["adapter_decision"] = choice["decision"]
        print(f"接头选择：{row['sample']}；{choice['decision']}；{choice['sequence'] or '未选择'}", flush=True)
        if not (choice["sequence"] or choice["decision"] in {"USER_NONE", "NOT_DETECTED_NO_SIGNAL"}):
            blocked.append(f"{row['sample']}={choice['decision']}")
    write_table(output / "tables/adapter_selection.tsv", ("sample", "decision", "sequence"),
                [{key: choice[key] for key in ("sample", "decision", "sequence")} for choice in choices])
    if blocked:
        raise ValueError("接头选择未通过，未启动全量剪切；见 reports/adapter_selection：" + "; ".join(blocked))
    print(f"2/3 fastp：{jobs} 库并行 × 每库 {workers} 工作线程；4 GiB/库估算，非硬上限", flush=True)
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        results = list(pool.map(lambda row: run_library(row, output, logs, workers), rows))
    summaries, sources = zip(*results)
    print(f"3/3 清洁 FastQC：{qc_jobs} 库并行，每任务 1 线程", flush=True)
    with ThreadPoolExecutor(max_workers=qc_jobs) as pool:
        clean_qc = list(pool.map(lambda item: run_fastqc(item["sample"], item["clean_fastq"], "clean", output, qc_version), summaries))
    save_qc_tables(output, raw_qc + clean_qc)
    with ThreadPoolExecutor(max_workers=qc_jobs) as pool:
        checks = list(pool.map(lambda item: residuals(Path(item["clean_fastq"]), catalog, item["selected_adapter"]), summaries))
    for summary, raw, clean, check in zip(summaries, raw_qc, clean_qc, checks):
        if raw["total_reads"] != summary["input_reads"] or clean["total_reads"] != summary["clean_reads"]:
            raise ValueError(f"{summary['sample']} FastQC 与 fastp 的 reads 数不一致")
        summary.update(raw_fastqc_adapter_status=raw["adapter_status"],
                       clean_fastqc_adapter_status=clean["adapter_status"], fastqc_version=qc_version,
                       adapter_review="REVIEW" if check["failed"] or needs_review(clean) else "NO_FLAG_NOT_PROOF",
                       adapter_qc_status="FAIL" if check["failed"] else "REVIEW" if needs_review(clean) else "PASS",
                       adapter_long_residual_reads=max(check["long_matches"].values(), default=0))
        (output / "tables" / f"{summary['sample']}.adapter_residual.json").write_text(
            json.dumps(check, indent=2) + "\n")
    write_table(output / "tables/summary.tsv", tuple(summaries[0]), summaries)
    write_table(output / "tables/samples.tsv", FIELDS, [{key: row[key] for key in FIELDS} for row in rows])
    manifest = dict(fastp_version=VERSION, fastqc_version=qc_version,
                    fastqc=[{key: qc[key] for key in ("sample", "stage", "command", "html", "zip")}
                            for qc in raw_qc + clean_qc],
                    samples_table=str(table), samples_sha256=sha256(table),
                    project_config_sha256=sha256(ROOT / "config/project.env"),
                    md5_file=md5_file, md5_sha256=md5_hash, workers_per_library=workers,
                    concurrent_libraries=jobs, inputs=sources, adapter_catalog=catalog,
                    umi_policy="UNKNOWN is not NONE; no UMI extraction or deduplication",
                    scope="raw FastQC -> adapter selection -> fastp -> clean FastQC + full residual scan; PAREsnip2 not run")
    (output / "sources.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n")
    unknown = sum(row["umi"] == "UNKNOWN" for row in rows)
    reviews = sum(row["adapter_review"] == "REVIEW" for row in summaries)
    message = (f"FastQC → fastp → FastQC 完成：{len(rows)} 个独立文库；UMI 未确认：{unknown} 个。\n"
               f"接头需审查：{reviews} 个；见 tables/summary.tsv 及两张 FastQC 接头/高频序列证据表。\n"
               "AUTO 使用目录结构证据与 fastp 候选；未把诊断列名当完整接头。\n"
               "未提取 UMI、未删除重复 reads、未裁剪 5′ 端；未按 19–21 nt 截短。\n"
               "自动接头检测不等于确认建库结构；未检出不等于没有接头。\n"
               "此完成标记仅指预处理成功，不表示 UMI 已排除、适合直接评分或靶标已验证。\n"
               "后续由02准备输入、03运行PAREsnip2；建库结构未知的限制继续保留。\n")
    (output / "SUMMARY.txt").write_text(message, encoding="utf-8")
    if reviews:
        raise ValueError(f"{reviews} 库残留复查需处理，保留所有结果和报告但不标记完成；见 tables/summary.tsv")
    (output / "complete.done").write_text("fastqc_fastp_fastqc_preprocessing_only\n", encoding="utf-8")
    print(message + f"输出：{output}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        sys.exit(f"降解组预处理停止（未标记完成）：{error}")
