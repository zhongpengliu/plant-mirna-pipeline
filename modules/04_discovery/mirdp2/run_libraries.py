#!/usr/bin/env python3
"""Run each library through the registered miRDeep-P2 engine."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import subprocess
import sys

BRANCH = Path(__file__).resolve().parent
ROOT = BRANCH.parents[2]
sys.path.insert(0, str(BRANCH.parent / "lib"))
from discovery import library_resource_budget, validate_libraries


def local_engine_source(engine, threads):
    genome_alignment = 'bowtie -a -v $var $large $bowtie_index -f $results_folder/${filename}/${filename}.fa >'
    precursor_index = 'if [ $bt2tag == "false" ]; then\n\tbowtie-build -f'
    original = engine.read_text()
    if original.count(genome_alignment) != 1 or original.count(precursor_index) != 1:
        raise ValueError("miRDeep-P2 已注册入口与预期的 1.1.4 版本不符")
    # An empty precursor FASTA has no signatures. Bowtie cannot build an empty index.
    empty_precursors = '''if [ $bt2tag == "false" ] && [ ! -s "$results_folder/${filename}/${filename}_precursors.fa" ]; then
\t: > "$results_folder/${filename}/${filename}_precursors.aln"
\t: > "$results_folder/${filename}/${filename}_precursors.bst"
elif [ $bt2tag == "false" ]; then
\tbowtie-build -f'''
    threaded_alignment = genome_alignment.replace("bowtie ", f"bowtie -p {threads} ", 1)
    return original.replace(genome_alignment, threaded_alignment).replace(precursor_index, empty_precursors)


def run_library(row, command, work, results, logs):
    sample = row["sample"]
    stem = Path(row["fastq"]).stem
    directory = results / stem
    scratch = work / stem
    scratch.mkdir()
    log = logs / f"03_{sample}.log"
    print(f"开始：{sample}；日志：{log}", flush=True)
    with log.open("x") as handle:
        try:
            subprocess.run(command + ["-i", row["fastq"]], cwd=scratch,
                           stdout=handle, stderr=subprocess.STDOUT, check=True)
        except subprocess.CalledProcessError as error:
            raise RuntimeError(f"{sample} 的 miRDeep-P2 失败，退出码 {error.returncode}；"
                               f"查看 {log} 和 {directory}/ 中的引擎日志") from error

    progress = directory / "progress_log"
    prediction = directory / f"{stem}_filter_P_prediction"
    if not progress.is_file() or "end..." not in progress.read_text().splitlines() or not prediction.is_file():
        raise RuntimeError(f"{sample} 缺少完整的植物筛选结果；查看 {log}")
    with prediction.open() as handle:
        if any(len(line.rstrip("\n").split("\t")) != 8 for line in handle):
            raise RuntimeError(f"{sample} 的候选结果不是 8 列：{prediction}")
    print(f"完成：{sample}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--engine", type=Path, required=True)
    parser.add_argument("--genome", type=Path, required=True)
    parser.add_argument("--index", type=Path, required=True)
    parser.add_argument("--index-format", choices=("ebwt", "ebwtl"), required=True)
    parser.add_argument("--threads", type=int, required=True, help="project CPU budget")
    args = parser.parse_args()
    try:
        libraries = validate_libraries(ROOT, "mirdp2")
        configured = library_resource_budget(ROOT, "miRDeep-P2", args.threads)
        jobs, rnafold_threads = configured or (1, args.threads)
        bowtie_threads = rnafold_threads if configured else 1
        jobs = min(jobs, len(libraries))
        engine = args.engine.resolve(strict=True)
        source = local_engine_source(engine, bowtie_threads)

        work = BRANCH / "work"
        results = BRANCH / "results/run"
        logs = BRANCH / "logs"
        if any(path.exists() or path.is_symlink() for path in (results, work)):
            raise ValueError("results/run 或 work 已存在；请使用独立目录")
        work.mkdir()
        results.mkdir(parents=True)
        local = work / "engine"
        local.mkdir()
        (local / "scripts").symlink_to(engine.parent / "scripts", target_is_directory=True)
        engine = local / engine.name
        engine.write_text(source)
        # -e passes any failing child command back to the library scheduler.
        command = ["bash", "-e", str(engine),
                   "-g", str(args.genome), "-x", str(args.index), "-q",
                   "-o", str(results), "-p", str(rnafold_threads)]
        if args.index_format == "ebwtl":
            command.append("--large-index")
        print(f"miRDeep-P2：{len(libraries)} 库，最多同时 {jobs} 库；"
              f"每库 RNAfold {rnafold_threads} 线程、第二次基因组 Bowtie {bowtie_threads} 线程。", flush=True)
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            futures = [pool.submit(run_library, row, command, work, results, logs) for row in libraries]
            try:
                for future in as_completed(futures):
                    future.result()
            except Exception:
                for future in futures:
                    future.cancel()
                raise
        print(f"miRDeep-P2 完成：{len(libraries)} 个文库的预测文件在 {results}/")
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(1, f"miRDeep-P2 停止：{error}\n")


if __name__ == "__main__":
    main()
