#!/usr/bin/env python3
"""使用 sRNAminer sRNA_target 的原引擎及默认配对参数；不重写预测算法。"""

import argparse
import os
import re
import shlex
import shutil
import subprocess
from pathlib import Path


def run(work, logs, threads, output):
    # 与作者 sRNA_Target_for_total() 的定位方式相同，不猜测 Conda site-packages 路径。
    import sRNAminer.sRNAminer as entry
    jar = Path(entry.__file__).resolve().parent / "scripts" / "sRNAminer.jar"
    aligner, java = shutil.which("fasta36"), shutil.which("java")
    if not jar.is_file() or not aligner or not java:
        raise SystemExit("mirna-srnaminer 中缺少官方 JAR、java 或 fasta36。")
    failure = work / "aligner.failed"
    failure.unlink(missing_ok=True)
    # 失败现场可以保留；但不能把上一轮的临时输出认作本轮新结果。
    output.unlink(missing_ok=True)
    (logs / "aligner.stderr.log").write_text("")
    env = dict(os.environ, SRNAMINER_ALIGNER=aligner, SRNAMINER_LOG_DIR=str(logs),
               SRNAMINER_FAILURE=str(failure))
    env["PATH"] = str(Path(__file__).resolve().parent / "shims") + os.pathsep + env["PATH"]
    # 官方 Python 包装器会吞掉 Java stderr；直接运行同一类以保留报错和完成记录。
    command = [java, "-cp", str(jar), "biocjava.bioDoer.miRNA.TargetSoPipe",
               "--inMIRfa", str(work / "mature.fa"), "--inGenomeFa", str(work / "transcripts.fa"),
               "--outTable", str(output), "--isFragment", "false", "--maxThreadNum", str(threads),
               "--searchRevCom", "false", "--deleteTmp", "true", "--evalue", "10000",
               "--maxMisM", "6", "--score", "5"]
    print(shlex.join(command), flush=True)
    log = logs / "tool.log"
    with log.open("w") as handle:
        subprocess.run(command, cwd=work, env=env, stdout=handle, stderr=subprocess.STDOUT, check=True)
    text = log.read_text(errors="replace")
    total = re.search(r"Totally\s+\[(\d+)\]\s+to be Executed", text)
    finished = {int(value) for value in re.findall(r"SubJob\s+\[(\d+)\]\s+is Finished", text)}
    complete = re.search(r"(?m)^.*:\s*\.{5}\s+Finished\s+\.{6}\s*$", text)
    if (failure.exists() or not output.is_file() or not total
            or int(total[1]) < 1 or not complete
            or finished != set(range(1, int(total[1]) + 1))
            or re.search(r"Exception|Error:|Cannot|not found|OutOfMemory|Killed|Aborted", text, re.I)):
        raise SystemExit(f"sRNAminer 内部任务未全部正常完成；请看 {log}")
    # 只核对原始文件格式与本轮输入编号；不筛命中、不改变作者分数或坐标。
    query_ids = {line[1:].strip() for line in (work / "mature.fa").open() if line.startswith(">")}
    target_ids = {line[1:].strip() for line in (work / "transcripts.fa").open() if line.startswith(">")}
    with output.open() as handle:
        for number, line in enumerate(handle, 1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 10 or fields[0] not in query_ids or fields[1] not in target_ids:
                raise SystemExit(f"sRNAminer 原始输出第 {number} 行格式或输入编号不符：{output}")
    print(f"sRNAminer 官方子任务全部完成：{total[1]}；原始结果：{output}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--log-dir", type=Path, required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    run(args.work_dir.resolve(), args.log_dir.resolve(), args.threads, args.output.resolve())
