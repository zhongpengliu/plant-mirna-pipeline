#!/usr/bin/env python3
"""有界并行独立样本；v2.2.0 起按 01b 的 library_structure.json 选择分支（见 branches.py）。

plain 分支的接头/质量/长度参数与 v2.1.12 完全相同；其它分支见 branches.py 文件头。
没有 library_structure.json 时停止，提示先运行 01b。
"""
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "modules/02_trim_clean/lib"))
from project import load_samples, settings, tool_cmd as tool  # noqa: E402
import library_structure  # noqa: E402
import pipeline_config  # noqa: E402
from branches import QUALITY, build_plan  # noqa: E402


def allocation(threads, memory_gb, cores, samples):
    # Trim Galore v2：cores>=2 时保守预留 4 个辅助线程；单核路径无需该开销。
    cores = min(cores, threads - 4) if threads >= 6 else 1
    cost = cores + 4 if cores > 1 else 1
    return cores, min(samples, threads // cost, memory_gb)


def run_plan(plan, log):
    print(f"开始 02（{plan.branch}）：{plan.sample}；日志：{log}", flush=True)
    plan.workdir.mkdir(parents=True, exist_ok=True)
    with log.open("w") as handle:
        handle.write(f"# library_structure: {plan.branch}\n# quality_cutoff: {QUALITY}\n")
        for note in plan.notes:
            handle.write(f"# note: {note}\n")
        for name, argv in plan.steps:
            handle.write(f"# step {name}: " + " ".join(argv) + "\n")
            handle.flush()
            result = subprocess.run(argv, stdout=handle, stderr=subprocess.STDOUT)
            if result.returncode:
                plan.final.unlink(missing_ok=True)   # 不留下半成品，避免下游误用
                raise ValueError(f"{plan.sample} 的 {name} 失败（exit={result.returncode}）：{log}")
    stats = plan.workdir / "umi_dedup.tsv"
    report = {"sample": plan.sample, "branch": plan.branch, "final": str(plan.final),
              "notes": "; ".join(plan.notes)}
    if stats.exists():
        with stats.open() as handle:
            report.update(next(csv.DictReader(handle, delimiter="\t")))
    # 中间文件体积接近原始数据，成功后删除；日志与统计保留在 logs/ 与 branch_report.tsv
    if plan.workdir.exists():
        for keep in ("umi_tools_extract.log", "umi_dedup.tsv"):
            if (plan.workdir / keep).exists():
                shutil.copy2(plan.workdir / keep, log.parent / f"{plan.sample}.{keep}")
        shutil.rmtree(plan.workdir)
    print(f"02 完成：{plan.sample}", flush=True)
    return report


def check_tools(kind):
    """UMI 分支需要 mirna-qc 中的 umi_tools；没装就明确停止，不假装已安装。"""
    if kind != "qiaseq_umi":
        return
    probe = subprocess.run(tool("mirna-qc", "umi_tools", "--version"), text=True, capture_output=True)
    if probe.returncode:
        raise ValueError("library_structure=qiaseq_umi 需要 UMI-tools，但 mirna-qc 环境中没有 umi_tools；"
                         "请运行 bash modules/02_trim_clean/lib/install_umi_tools.sh（固定 1.1.6）后重跑 02")


def check_trim_galore(kind, jobs):
    """多样本并行依赖 Trim Galore 2.x 线程模型（仅 Trim Galore 分支）。"""
    if jobs <= 1 or kind not in ("plain", "umi_in_header"):
        return
    version = subprocess.run(tool("mirna-qc", "trim_galore", "--version"), text=True, capture_output=True, check=True)
    if not re.search(r"(?i)trim[_ -]?galore\s+(?:version\s+|v)?2\.", version.stdout + version.stderr):
        raise ValueError("多样本并行使用 Trim Galore 2.x 线程模型；请按 setup.sh 安装固定的 2.3.0")


def link_input(module, row):
    """inputs/<sample>.fq.gz → 原始 FASTQ；已有链接必须指向同一文件。"""
    source = Path(row["fastq"])
    link = module / "inputs" / f"{row['sample']}.fq.gz"
    if link.exists() or link.is_symlink():
        if not link.is_symlink() or link.resolve() != source:
            raise ValueError(f"已有输入与样本表不一致：{link}")
    else:
        link.symlink_to(source)
    return link


def write_branch_report(path, rows, reports):
    order = {r["sample"]: i for i, r in enumerate(rows)}
    fields = ["sample", "branch", "final", "reads_in", "reads_out", "duplicates_removed",
              "duplicate_fraction", "umi_lengths", "notes"]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n", restval="NA",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(sorted(reports, key=lambda r: order[r["sample"]]))


def run_parallel(plans, jobs):
    reports = []
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = [pool.submit(run_plan, *item) for item in plans]
        try:
            for future in as_completed(futures):
                reports.append(future.result())
        except BaseException:
            for future in futures:
                future.cancel()
            raise
    return reports


def main():
    config = settings(ROOT)
    library_structure.trim_mode(config)
    umi = pipeline_config.umi_settings(pipeline_config.load_checked())
    rows = load_samples(ROOT, require_fastq=True)
    lib = library_structure.load(ROOT, rows)
    kind = lib["library_structure"]
    print(f"建库结构：{kind}（{lib['decision']['status']}；{lib['_path']}）", flush=True)
    for warning in lib["decision"].get("warnings", []):
        print(f"警告（01b）：{warning}", flush=True)
    check_tools(kind)
    cores, jobs = allocation(int(config["MIRNA_THREADS"]), int(config["MIRNA_MEMORY_GB"]),
                            int(config["MIRNA_TRIM_CORES"]), len(rows))
    check_trim_galore(kind, jobs)
    module = ROOT / "modules/02_trim_clean"
    for folder in ("inputs", "results", "logs"):
        (module / folder).mkdir(parents=True, exist_ok=True)
    plans = []
    # 全部输入先核对，避免最后一个样本的旧结果导致前面的任务已启动。
    for row in rows:
        clean = Path(row["clean_fastq"])
        if clean.exists():
            raise ValueError(f"已有 clean FASTQ，请继续评估或使用独立新工程：{clean}")
        plan = build_plan(row, lib, config, module, cores, link_input(module, row), umi)
        if plan.final != clean:
            raise ValueError(f"内部错误：{row['sample']} 的分支输出 {plan.final} 与样本表 clean_fastq 不一致")
        if plan.workdir.exists():
            shutil.rmtree(plan.workdir)   # 上次失败留下的中间文件；最终文件已在上面检查过
        plans.append((plan, module / "logs" / f"{row['sample']}.trim.log"))
    # 记录本次使用的 01b 结论，便于追溯
    used = {k: v for k, v in lib.items() if not k.startswith("_")}
    (module / "results" / "library_structure.used.json").write_text(
        json.dumps(used, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"资源分配：{jobs} 个样本同时运行；每样本 --cores {cores}；总 CPU 预算 {config['MIRNA_THREADS']}", flush=True)
    reports = run_parallel(plans, jobs)
    work_root = module / "results" / "_work"
    if work_root.is_dir() and not any(work_root.iterdir()):
        work_root.rmdir()
    write_branch_report(module / "results" / "branch_report.tsv", rows, reports)
    if kind in library_structure.UMI_TYPES:
        print("UMI 去重统计见 modules/02_trim_clean/results/branch_report.tsv；下游计数为去重后的分子数。", flush=True)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        sys.exit(f"去接头停止：{error}")
