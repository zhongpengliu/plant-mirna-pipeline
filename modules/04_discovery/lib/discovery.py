#!/usr/bin/env python3
"""Portable discovery preparation and explicit sample/result association."""
import argparse
import configparser
import csv
import gzip
import importlib.util
import os
import shutil
import subprocess
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))
import pipeline_config  # noqa: E402


def samples(root=ROOT):
    spec = importlib.util.spec_from_file_location("mirna_project", root / "scripts/project.py")
    project = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(project)
    return project.load_samples(root)


def reference_link(target, link, root):
    target = Path(target).resolve()
    if link.is_symlink() or link.exists():
        if link.resolve() != target:
            raise ValueError(f"现有链接/文件与配置不符：{link}")
        return
    try:
        target.relative_to(root.resolve())
        destination = os.path.relpath(target, link.parent)
    except ValueError:
        destination = str(target)
    link.symlink_to(destination)


def prepare_reads(root, branch, genome):
    rows = samples(root)
    output = root / "modules/04_discovery" / branch
    inputs = output / "inputs"
    if inputs.exists() or inputs.is_symlink():
        # P2 安装资源随代码包放在 inputs/，不属于已准备的分析输入。
        reference_names = {"ncRNA_rfam15_1.fa.gz", "ncRNA_rfam.tar.gz", "rfam15_1_family.txt.gz",
                           "rfam15_1_selected_families.tsv", "RFAM15_1_PROVENANCE.txt"}
        references_only = (branch == "mirdp2" and inputs.is_dir() and not inputs.is_symlink()
                           and all(p.name in reference_names and p.is_file() and not p.is_symlink()
                                   for p in inputs.iterdir()))
        if not references_only:
            raise ValueError(f"inputs 已存在，拒绝复用可能过期的准备 FASTQ；请保留现场并使用新工程：{inputs}")
    paths = []
    for row in rows:
        source = Path(row["clean_fastq"])
        if not source.is_absolute():
            source = root / source
        if not source.is_file() or not source.stat().st_size:
            raise ValueError(f"缺少 clean FASTQ：{source}")
        paths.append((row["sample"], source))
    if not genome.is_file() or not genome.stat().st_size:
        raise ValueError(f"缺少配置基因组：{genome}")
    (inputs / "reads").mkdir(parents=True, exist_ok=True)
    (output / "logs").mkdir(exist_ok=True)
    (output / "results").mkdir(exist_ok=True)
    reference_link(genome, inputs / "genome.fa", root)
    libraries = []
    for sample, source in paths:
        dest = inputs / "reads" / f"{sample}_trimmed.fq"
        if not dest.is_file() or not dest.stat().st_size:
            temporary = dest.with_suffix(".fq.tmp")
            try:
                with gzip.open(source, "rb") as src, temporary.open("wb") as dst:
                    shutil.copyfileobj(src, dst)
                temporary.replace(dest)
            finally:
                temporary.unlink(missing_ok=True)
        libraries.append(dict(sample=sample, clean_fastq=str(source.resolve()), fastq=str(dest.resolve())))
    with (inputs / "libraries.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=("sample", "clean_fastq", "fastq"), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(libraries)
    if branch == "mirdp2":
        (inputs / "fastq_list.txt").write_text("".join(row["fastq"] + "\n" for row in libraries))
    return libraries


def p2_libraries(libraries_path):
    """Parse a saved library map without requiring the originating project config."""
    with libraries_path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"sample", "fastq"} <= set(reader.fieldnames or []):
            raise ValueError(f"来源表缺少 sample/fastq：{libraries_path}")
        rows = list(reader)
    names = [r["sample"] for r in rows]
    if any(not r.get("fastq") for r in rows):
        raise ValueError("来源表的 FASTQ 路径为空")
    stems = [Path(r["fastq"]).stem for r in rows]
    if not rows or any(not n for n in names) or len(set(names)) != len(names) or len(set(stems)) != len(stems):
        raise ValueError("来源表必须有不重复的样本和 FASTQ 文件名")
    return rows


def p2_files(run_dir, libraries_path):
    files = []
    for row in p2_libraries(libraries_path):
        stem = Path(row["fastq"]).stem
        folder = run_dir / stem
        # P2 suffixes can include its parameter string; search only this declared library.
        found = sorted(folder.glob("*_filter_P_prediction"))
        if len(found) != 1:
            raise ValueError(f"样本 {row['sample']} 需要一份最终植物筛选结果，找到 {len(found)}：{folder}")
        files.append((row["sample"], found[0]))
    return files


def validate_libraries(root, branch, threads=None):
    """Reject stale prepared inputs after the user changes the active manifest."""
    current = samples(root)
    output = root / "modules/04_discovery" / branch
    libraries = p2_libraries(output / "inputs/libraries.tsv")
    if [r["sample"] for r in libraries] != [r["sample"] for r in current]:
        raise ValueError("准备文库与当前样本清单不一致；请重新准备输入")
    if any(not Path(r["fastq"]).is_file() or not Path(r["fastq"]).stat().st_size for r in libraries):
        raise ValueError("准备 FASTQ 缺失或为空")
    paths = [r["fastq"] for r in libraries]
    if branch == "mirdp2":
        if paths != (output / "inputs/fastq_list.txt").read_text().splitlines():
            raise ValueError("FASTQ 列表与文库来源表不一致")
    else:
        ini = configparser.ConfigParser(interpolation=None)
        ini.read(output / "inputs/miRador.ini")
        if ini["Libraries"]["libFilenamesList"].split(",") != paths or ini["Libraries"]["libFolder"]:
            raise ValueError("miRador 运行配置与文库来源表不一致")
        if threads is not None:
            general = ini["General"]
            prepared = (general.getint("libraryJobs", fallback=1), general.getint("nthreads"))
            if prepared != mirador_library_resources(root, threads):
                raise ValueError("config/config.yaml 与已准备的 miRador 资源不一致，请在新目录重新准备")
    return libraries


def mirador_worker_limit(value, key, threads):
    if not value.isascii() or not value.isdecimal() or not 1 <= int(value) <= threads:
        raise ValueError(f"{key} 必须为不超过 MIRNA_THREADS 的正整数")
    return int(value)


RESOURCE_FIELDS = pipeline_config.DISCOVERY_RESOURCES


def library_resource_settings(root):
    """config.yaml 的 04 逐库资源段；解析与校验统一由 scripts/pipeline_config.py 完成。"""
    config = root / "config/config.yaml"
    if not config.exists():
        return {}
    return pipeline_config.discovery_resources(pipeline_config.load_config(config))


def library_resource_budget(root, program, threads):
    resources = library_resource_settings(root).get(program)
    if resources is None:
        return None
    jobs, threads_per_library = (resources[key] for key in RESOURCE_FIELDS[program])
    if jobs * threads_per_library > threads:
        raise ValueError(f"{program} 配置需要 {jobs} × {threads_per_library} 个线程，超过 MIRNA_THREADS={threads}")
    return jobs, threads_per_library


def mirador_library_resources(root, threads):
    return library_resource_budget(root, "miRador", threads) or (1, threads)


def prepare_mirador(root, shared, genome, organism, threads, einverted_jobs="", annotation_jobs=""):
    if not organism.strip():
        raise ValueError("请配置 MIRNA_ORGANISM（miRBase organism code）")
    source = shared / "sources/miRador"
    if not (source / "miRador/__main__.py").is_file():
        raise ValueError(f"缺少共享 miRador 源码：{source}；先执行 setup.sh 注册/安装")
    default_jobs = os.environ.get("MIRADOR_JOBS", str(min(4, threads)))
    einverted_jobs = mirador_worker_limit(
        einverted_jobs or default_jobs, "MIRADOR_EINVERTED_JOBS", threads)
    annotation_jobs = mirador_worker_limit(
        annotation_jobs or default_jobs, "MIRADOR_ANNOTATION_JOBS", threads)
    library_jobs, bowtie_threads = mirador_library_resources(root, threads)
    output = root / "modules/04_discovery/mirador"
    # 仅给固定版本的两处进程池设置独立上限，保留任务顺序和预测逻辑。
    driver = source / "miRador/miRador.py"
    driver_text = driver.read_text()
    # Apply the library scheduling patch without writing to the installed source.
    patch_file = output / "parallel_libraries.patch"
    patch_result = subprocess.run(
        ["patch", "-s", "-f", "-F", "0", "-o", "-", "-r", "/dev/null", str(driver), str(patch_file)],
        capture_output=True, text=True)
    if patch_result.returncode != 0:
        raise ValueError(f"miRador 上游源码与逐库并行补丁不符：{patch_file}")
    scan_pool = (
        "if(len(GenomeClass.chrFilenamesList) < nproc):\n"
        "                pool = multiprocessing.Pool(len(GenomeClass.chrFilenamesList))\n"
        "            else:\n"
        "                pool = multiprocessing.Pool(nproc)"
    )
    replacements = (
        ("nproc = int(round(int(multiprocessing.cpu_count()*.5),1))",
         f"nproc = {annotation_jobs}\n        einverted_jobs = {einverted_jobs}"),
        (scan_pool, "pool = multiprocessing.Pool(min(len(GenomeClass.chrFilenamesList), einverted_jobs))"),
        ('if(parallel):\n            logger.info("Running einverted in parallel")',
         'if(parallel and einverted_jobs > 1):\n            logger.info("Running einverted in parallel")'),
        ('if(parallel):\n        logger.info("Running sequence alignment in parallel")',
         'if(parallel and nproc > 1):\n        logger.info("Running sequence alignment in parallel")'),
    )
    patched_driver = patch_result.stdout
    for original, bounded in replacements:
        if patched_driver.count(original) != 1:
            raise ValueError("miRador 源码的并行资源语句与固定版本不符，拒绝盲目修改")
        patched_driver = patched_driver.replace(original, bounded)
    compile(patched_driver, str(driver), "exec")
    libraries = prepare_reads(root, "mirador", genome)
    work = output / "work/miRador"
    if not work.exists():
        shutil.copytree(source, work, symlinks=False, ignore=shutil.ignore_patterns(".git", "__pycache__"))
    work_driver = work / "miRador/miRador.py"
    if work_driver.read_text() != driver_text:
        raise ValueError("miRador 工作副本已有修改，拒绝覆盖")
    with (work_driver.parent / "process_libraries.py").open("x") as worker:
        worker.write((output / "process_libraries.py").read_text())
    work_driver.write_text(patched_driver)
    (work / "PROJECT_RESOURCE_PATCH.txt").write_text(
        f"Source: {driver}\n"
        f"MIRNA_THREADS={threads}; MIRADOR_EINVERTED_JOBS={einverted_jobs}; "
        f"MIRADOR_ANNOTATION_JOBS={annotation_jobs}\n"
        f"parallel_libraries={library_jobs}; bowtie_threads_per_library={bowtie_threads}\n")
    ini = configparser.ConfigParser(interpolation=None)
    ini.optionxform = str
    ini.read(output / "miRador.ini")
    ini["Genome"]["genomeFilename"] = str((output / "inputs/genome.fa").absolute())
    ini["Libraries"]["libFilenamesList"] = ",".join(row["fastq"] for row in libraries)
    ini["Libraries"]["libFolder"] = ""
    ini["miRBase"]["organism"] = organism
    ini["General"]["nthreads"] = str(bowtie_threads)
    ini["General"]["libraryJobs"] = str(library_jobs)
    ini["General"]["parallel"] = "1" if max(einverted_jobs, annotation_jobs) > 1 else "0"
    ini["General"]["outputFolder"] = str(output / "results/run")
    with (output / "inputs/miRador.ini").open("w") as handle:
        ini.write(handle)
    print(f"miRador 资源：最多同时处理 {min(library_jobs, len(libraries))} 库，每库 Bowtie {bowtie_threads} 线程；"
          f"einverted 最多 {einverted_jobs} 个进程；"
          f"候选序列比对最多 {annotation_jobs} 个进程（分阶段运行）。")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("prepare-reads", "prepare-mirador", "p2-files",
                                            "validate-libraries", "srnaminer-resources",
                                            "shortstack-prepare-jobs"))
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--branch", choices=("mirador", "mirdp2"), default="mirdp2")
    parser.add_argument("--shared", type=Path)
    parser.add_argument("--genome", type=Path)
    parser.add_argument("--organism", default="")
    parser.add_argument("--threads", type=int)
    parser.add_argument("--einverted-jobs", default="")
    parser.add_argument("--annotation-jobs", default="")
    parser.add_argument("--run-dir", type=Path)
    parser.add_argument("--libraries", type=Path)
    args = parser.parse_args()
    try:
        if args.command == "prepare-reads":
            prepare_reads(args.root.resolve(), args.branch, args.genome.resolve())
        elif args.command == "prepare-mirador":
            threads = 1 if args.threads is None else args.threads
            if threads < 1:
                raise ValueError("MIRNA_THREADS 必须为正整数")
            prepare_mirador(args.root.resolve(), args.shared.resolve(), args.genome.resolve(),
                            args.organism, threads, args.einverted_jobs, args.annotation_jobs)
        elif args.command == "validate-libraries":
            validate_libraries(args.root.resolve(), args.branch, args.threads)
        elif args.command == "shortstack-prepare-jobs":
            if args.threads is None or args.threads < 1:
                raise ValueError("MIRNA_THREADS 必须为正整数")
            settings = library_resource_settings(args.root).get("ShortStack", {})
            print(min(settings.get("prepare_parallel_libraries", 1), max(1, args.threads // 4)))
        elif args.command == "srnaminer-resources":
            settings = library_resource_settings(args.root).get("sRNAminer")
            if settings is not None:
                threads = settings["threads"]
                if args.threads is None or threads > args.threads:
                    raise ValueError(f"sRNAminer threads={threads} 超过 MIRNA_THREADS={args.threads}")
                jobs = min(settings.get("parallel_libraries", args.threads), args.threads)
                print(threads, jobs)
        else:
            for sample, file in p2_files(args.run_dir.resolve(), args.libraries.resolve()):
                print(f"{sample}\t{file}")
    except (OSError, ValueError) as error:
        parser.exit(1, f"discovery 停止：{error}\n")


if __name__ == "__main__":
    main()
