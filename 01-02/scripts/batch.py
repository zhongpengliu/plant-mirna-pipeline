"""并行处理单个样本。输入或工具失败只隔离该样本，程序错误和共享资源故障仍中止作业。"""
import csv
import os
import subprocess
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path
from zipfile import BadZipFile

from fastq_io import write_table
from project import PER_TILE
from sampling import table


def run_samples(worker, rows, folder, *, threads=False):
    executor = ThreadPoolExecutor if threads else ProcessPoolExecutor
    failures = []
    with executor(6) as pool:
        jobs = [(r["sample"], pool.submit(worker, r)) for r in rows]
        for name, job in jobs:
            try:
                result = job.result()
            except (FileExistsError, PermissionError):
                raise
            except (ValueError, OSError, EOFError, BadZipFile, subprocess.CalledProcessError) as err:
                # Linux 子进程被信号终止时保留失败，避免把计算故障当成样本不合格。
                if isinstance(err, subprocess.CalledProcessError) and err.returncode < 0:
                    raise
                # 磁盘写满、程序缺失等不是样本问题，保留非零退出。
                if isinstance(err, OSError) and err.errno not in (None, 2):
                    raise
                if isinstance(err, FileNotFoundError) and err.filename in ("fastqc", "cutadapt", "seqkit", "gzip"):
                    raise
                message = " ".join(str(err).split())
                failures.append(dict(sample=name, step=folder.name, reason=message))
                print(name, "FAIL", folder, message, flush=True)
                continue
            yield result
    if failures:
        write_table(folder / "failures.tsv", failures)


def failures_in(*folders):
    errors = {}
    for folder in folders:
        path = Path(folder) / "failures.tsv"
        if path.is_file():
            for row in table(path):
                errors[row["sample"]] = row["step"] + ": " + row["reason"]
    return errors


def qc_tools(path, folder):
    """FastQC 与 SeqKit 各自只接触该样本。六个样本并行，每个工具使用一线程。"""
    # 默认不评估 Per tile。开启时使用 FastQC 原始配置，两个模式只差这一项。
    limits = [] if PER_TILE else ["--limits", Path(__file__).with_name("fastqc_limits.txt")]
    # 共享盘上的字体缓存可能触发 SIGBUS。只对 FastQC 关闭字体缓存的内存映射。
    subprocess.run(["fastqc", *limits, "--threads", "1", "--outdir", folder/"fastqc", path],
                   check=True, env=dict(os.environ, FONTCONFIG_USE_MMAP="false"))
    output = subprocess.check_output(["seqkit", "stats", "--all", "--tabular", "--threads", "1", path], text=True)
    rows = list(csv.DictReader(output.splitlines(), delimiter="\t"))
    if len(rows) != 1 or Path(rows[0]["file"]).name != path.name:
        raise ValueError("SeqKit 样本或记录数不符")
    return rows[0]


def multiqc(folder, stats):
    write_table(folder/"seqkit_stats.tsv", stats)
    if not stats:
        return
    archives = [folder/"fastqc"/(Path(r["file"]).name.rsplit(".", 2)[0]+"_fastqc.zip") for r in stats]
    subprocess.run(["multiqc", *archives, "--outdir", folder/"multiqc", "--filename", "multiqc_report.html",
                    "--no-version-check", "--no-megaqc-upload", "--data-dir"], check=True)
    if not (folder/"multiqc/multiqc_report.html").stat().st_size:
        raise ValueError("MultiQC 报告为空")
