#!/usr/bin/env python3
"""使用 sRNAminer sRNA_target 的原引擎及默认配对参数；不重写预测算法。"""

import os
import re
import shlex
import shutil
import subprocess
from pathlib import Path


def run(work):
    logs = work
    output = work / "targets.partial"
    # 与作者 sRNA_Target_for_total() 的定位方式相同，不猜测 Conda site-packages 路径。
    import sRNAminer.sRNAminer as entry
    jar = Path(entry.__file__).resolve().parent / "scripts" / "sRNAminer.jar"
    java = shutil.which("java")
    if not jar.is_file() or not java:
        raise SystemExit("mirna-srnaminer 中缺少官方 JAR 或 java。")
    # Java 的原参数决定查询分批。单线程只在 FASTA36 内生效，详见 shims/fasta36。
    aligner = Path(__file__).resolve().parent / "fasta36/bin/fasta36"
    if not aligner.is_file() or not os.access(aligner, os.X_OK):
        raise SystemExit("请在 09 先用 build_fasta36.sh 构建固定种子的 FASTA 36.3.8g。")
    failure = work / "aligner.failed"
    if failure.exists() or output.exists() or (work / "targets.raw.tsv").exists():
        raise FileExistsError("请在全新 sRNAminer 目录运行")
    env = dict(os.environ, SRNAMINER_ALIGNER=str(aligner), SRNAMINER_LOG_DIR=str(logs),
               SRNAMINER_FAILURE=str(failure))
    shims = Path(__file__).resolve().parent / "shims"
    if not os.access(shims/"fasta36", os.X_OK):
        raise SystemExit("缺少可执行的 shims/fasta36，不能确认引擎或退出码。")
    env["PATH"] = str(shims) + os.pathsep + env["PATH"]
    # 官方 Python 包装器会吞掉 Java stderr；直接运行同一类以保留报错和完成记录。
    command = [java, "-cp", str(jar), "biocjava.bioDoer.miRNA.TargetSoPipe",
               "--inMIRfa", str(work / "mature.fa"), "--inGenomeFa", str(work / "transcripts.fa"),
               "--outTable", str(output), "--isFragment", "false", "--maxThreadNum", "16",
               "--searchRevCom", "false", "--deleteTmp", "true", "--evalue", "10000",
               "--maxMisM", "6", "--score", "5"]
    print(f"FASTA36 {aligner} · seed 1 · FASTA worker 1 · Java maxThreadNum 16", flush=True)
    print(shlex.join(command), flush=True)
    log = logs / "tool.log"
    with log.open("w") as handle:
        subprocess.run(command, cwd=work, env=env, stdout=handle, stderr=subprocess.STDOUT, check=True)
    text = log.read_text(errors="replace")
    total = re.search(r"Totally\s+\[(\d+)\]\s+to be Executed", text)
    finished = {int(value) for value in re.findall(r"SubJob\s+\[(\d+)\]\s+is Finished", text)}
    complete = re.search(r"(?m)^.*:\s*\.{5}\s+Finished\s+\.{6}\s*$", text)
    if (failure.exists() or not (work/"aligner.stderr.log").is_file()
            or not output.is_file() or not total
            or int(total[1]) < 1 or not complete
            or finished != set(range(1, int(total[1]) + 1))
            or re.search(r"Exception|Error:|Cannot|not found|OutOfMemory|Killed|Aborted", text, re.I)):
        raise SystemExit(f"sRNAminer 内部任务未全部正常完成；请看 {log}")
    # 只核对原始文件格式与本轮输入编号；不筛命中、不改变作者分数或坐标。
    with (work / "mature.fa").open() as queries:
        query_ids = {line[1:].strip() for line in queries if line.startswith(">")}
    with (work / "transcripts.fa").open() as transcripts:
        target_ids = {line[1:].strip() for line in transcripts if line.startswith(">")}
    with output.open() as handle:
        for number, line in enumerate(handle, 1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 10 or fields[0] not in query_ids or fields[1] not in target_ids:
                raise SystemExit(f"sRNAminer 原始输出第 {number} 行格式或输入编号不符：{output}")
    print(f"sRNAminer 官方子任务全部完成：{total[1]}；原始结果：{output}", flush=True)


if __name__ == "__main__":
    run(Path("09b_srnaminer").resolve())
