"""运行 FastQC、读取接头和高频序列证据；不把诊断片段推断为完整接头。"""
import math
from pathlib import Path
import shlex
import subprocess
from zipfile import BadZipFile, ZipFile


def parse_report(path):
    """直接读取原始 ZIP 中的 fastqc_data.txt，不依赖 HTML 布局或解压路径。"""
    try:
        with ZipFile(path) as archive:
            members = [name for name in archive.namelist() if name.endswith("/fastqc_data.txt")]
            if len(members) != 1:
                raise ValueError(f"FastQC ZIP 缺少唯一 fastqc_data.txt：{path}")
            text = archive.read(members[0]).decode("utf-8-sig")
    except BadZipFile as error:
        raise ValueError(f"FastQC ZIP 损坏：{path}") from error
    lines = text.splitlines()
    if not lines or not lines[0].startswith("##FastQC\t"):
        raise ValueError(f"FastQC 报告头不正确：{path}")
    modules, section, status, header, body = {}, None, None, [], []
    for line in lines[1:]:
        if line == ">>END_MODULE":
            if section is None or section in modules:
                raise ValueError(f"FastQC 模块缺失或重复：{path}")
            modules[section] = dict(status=status, header=header, rows=body)
            section = None
        elif line.startswith(">>"):
            if section is not None:
                raise ValueError(f"FastQC 模块未结束：{path}")
            section, status = line[2:].split("\t")
            if status not in {"pass", "warn", "fail"}:
                raise ValueError(f"FastQC 模块状态无效：{path}")
            header, body = [], []
        elif section is not None and line.startswith("#"):
            header = line[1:].split("\t")
        elif section is not None and line:
            body.append(line.split("\t"))
    if section is not None or any(name not in modules for name in
                                  ("Basic Statistics", "Adapter Content", "Overrepresented sequences")):
        raise ValueError(f"FastQC 报告不完整：{path}")
    return lines[0].split("\t")[1], modules


def evidence(modules):
    """输出所有接头诊断列的最大累积百分比，以及原样高频序列；不选最高者作接头。"""
    adapter = modules["Adapter Content"]
    names = adapter["header"][1:]
    if not names or not adapter["rows"] or len(set(names)) != len(names):
        raise ValueError("FastQC Adapter Content 缺少接头诊断数据")
    maxima = [0.0] * len(names)
    for row in adapter["rows"]:
        if len(row) != len(names) + 1:
            raise ValueError("FastQC Adapter Content 列数不一致")
        for index, value in enumerate(map(float, row[1:])):
            if not math.isfinite(value) or not 0 <= value <= 100:
                raise ValueError("FastQC 接头百分比无效")
            maxima[index] = max(maxima[index], value)
    adapters = [dict(adapter_name=name, max_percent=value, module_status=adapter["status"].upper())
                for name, value in zip(names, maxima)]
    overrep = modules["Overrepresented sequences"]
    sequences = []
    for row in overrep["rows"]:
        if len(row) != 4 or int(row[1]) < 0 or not 0 <= float(row[2]) <= 100:
            raise ValueError("FastQC 高频序列行格式无效")
        sequences.append(dict(sequence=row[0], count=int(row[1]), percentage=float(row[2]),
                              possible_source=row[3]))
    return adapters, sequences


def run_fastqc(sample, source, stage, output, expected_version):
    """一份文件一个 FastQC 任务；阶段并发由主入口统一预算。"""
    directory = output / "reports/fastqc" / stage / sample
    directory.mkdir(parents=True)
    args = ["fastqc", "--format", "fastq", "--threads", "1", "--outdir", str(directory), str(source)]
    log = output / "logs" / f"{sample}.{stage}.fastqc.log"
    print(f"FastQC {stage}：{sample}", flush=True)
    with log.open("w") as handle:
        handle.write(shlex.join(args) + "\n")
        handle.flush()
        if stage == "raw" and Path(source).suffix == ".gz":
            subprocess.run(["gzip", "-t", str(source)], stdout=handle, stderr=subprocess.STDOUT, check=True)
        subprocess.run(args, stdout=handle, stderr=subprocess.STDOUT, check=True)
    archives = list(directory.glob("*_fastqc.zip"))
    reports = list(directory.glob("*_fastqc.html"))
    if len(archives) != 1 or len(reports) != 1 or not reports[0].stat().st_size:
        raise ValueError(f"FastQC 输出不完整：{log}")
    version, modules = parse_report(archives[0])
    if version != expected_version:
        raise ValueError(f"FastQC 报告版本与运行版本不同：{log}")
    adapters, sequences = evidence(modules)
    statistics = dict(modules["Basic Statistics"]["rows"])
    count = int(statistics["Total Sequences"])
    if count <= 0:
        raise ValueError(f"FastQC 输入为空：{sample}/{stage}")
    return dict(sample=sample, stage=stage, total_reads=count, fastqc_version=version,
                adapter_status=modules["Adapter Content"]["status"].upper(), adapters=adapters,
                overrepresented=sequences, modules=modules, command=args,
                html=str(reports[0]), zip=str(archives[0]))


def needs_review(qc):
    # 只作“需要审查”的诊断标记，不据此剪 5′、polyA/polyG 或删除重复 reads。
    return (any(item["max_percent"] >= 1.0 for item in qc["adapters"]
                if item["adapter_name"].lower() not in {"polya", "polyg"})
            or any(item["percentage"] >= 0.1 and word in item["possible_source"].lower()
                   for item in qc["overrepresented"] for word in ("adapter", "primer")))
