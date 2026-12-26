"""02a 单端 FASTQ。固定接头与整条 RNA 过滤分两次统计，防止未命中被记作过长。"""
import json
import re
import subprocess
from batch import run_samples
from pathlib import Path

from project import CLEAN, ERROR_RATE, MAX_AER, MAX_LEN, MIN_LEN, MODE, OUT, OVERLAP, REPORTS, TRIMMED
from fastq_io import RAW, read_samples, write_table
from sampling import table


def check_mode(mode, min_read_length):
    if not (1 <= MIN_LEN <= MAX_LEN and 0 < MAX_AER < 1):
        raise ValueError("请检查 RNA 长度范围和 AER 阈值")
    if mode == "adapter_removed":
        return
    if mode not in ("fixed_adapter", "fixed_adapter_4N"):
        raise ValueError("HOLD：未确认结构或含 UMI，请先按建库方案核实并提取，不能自动裁剪")
    if OVERLAP < 1 or not 0 <= ERROR_RATE < 1:
        raise ValueError("请检查 overlap 和 error_rate")
    required = MAX_LEN + (8 if mode == "fixed_adapter_4N" else 0) + OVERLAP
    if min_read_length < required:
        raise ValueError(f"HOLD：最短读长 {min_read_length} nt 小于 {required} nt，不能统一丢弃未命中接头的 reads")


def inputs():
    samples = read_samples()
    raw = {r["sample"]: r for r in table(Path("01a_raw_qc/raw_qc_summary.tsv"))}
    decisions = table(Path("01b_validation/adapters.tsv"))
    ready = []
    for row, call in zip(samples, decisions, strict=True):
        name = row["sample"]
        if call["sample"] != name or call["status"] not in ("PASS", "FAIL"):
            raise ValueError("样本表与 01b 判定不匹配")
        if call["status"] == "FAIL":
            continue
        item = raw[name]
        if any(item[k] != v for k, v in row.items()):
            raise ValueError("样本表已变更")
        item.update(mode=call["mode"], decision=call["decision"], adapter_3p=call["adapter_3p"],
                    structure_01b=call["structure_01b"])
        ready.append(item)
    return ready


def cutadapt(label, args, source, output):
    report = REPORTS / f"{label}.cutadapt.json"
    with (REPORTS / f"{label}.txt").open("x") as log:
        subprocess.run(["cutadapt", "-j", "1", *args, "--json", report, "-o", output, source],
                       stdout=log, check=True)
    return json.loads(report.read_text())["read_counts"]


def clean(row):
    name = row["sample"]
    mode = row.get("mode", MODE)
    if "min_len" in row:
        check_mode(mode, int(row["min_len"]))
    if mode != "adapter_removed":
        if not re.fullmatch("[ACGT]+", row["adapter_3p"]) or len(row["adapter_3p"]) < OVERLAP:
            raise ValueError("接头无效")
    raw = int(row["reads"])
    source = RAW / row["fastq"]
    after = CLEAN / f"{name}.clean.fq.gz"
    missed, matched, rate = 0, "NA", "NA"
    # 第一轮：仅剪一次固定接头，允许 indels。输入已去接头时跳过。
    if mode != "adapter_removed":
        before = TRIMMED / f"{name}.adapter.fq.gz"
        a = cutadapt(name+".adapter", ["-a", row["adapter_3p"], "-O", str(OVERLAP),
                     "-e", str(ERROR_RATE), "-n", "1", "--discard-untrimmed"], source, before)
        missed, matched = a["filtered"]["discard_untrimmed"], a["read1_with_adapter"]
        if a["input"] != raw or a["output"] != matched or matched + missed != raw:
            raise ValueError(f"{name} 接头报告与原始数据不一致")
        rate = round(100*matched/raw, 6)
        source = before
    # 第二轮：普通文库不截短末端。只有确认两端各 4N 时，先去 4N 再按真实插入长度过滤。
    cuts = ["-u", "4", "-u", "-4"] if mode == "fixed_adapter_4N" else []
    b = cutadapt(name+".filter", [*cuts, "-m", str(MIN_LEN), "-M", str(MAX_LEN),
                 "--max-n", "0", "--max-aer", str(MAX_AER)], source, after)
    f = b["filtered"]
    if b["input"] != raw - missed:
        raise ValueError(f"{name} 过滤输入数量与前一步不一致")
    eligible = b["input"] - f["too_short"] - f["too_long"]
    # Cutadapt 5.2 的报告没有单列 AER。按互斥过滤结果计算，02c 再用质量值逐条验证。
    failed_aer = eligible - f["too_many_n"] - b["output"]
    if failed_aer < 0 or not b["output"]:
        raise ValueError(f"{name} 过滤统计异常或无合格 reads，查看 {REPORTS}")
    print(name, "raw", raw, "adapter", matched, "clean", b["output"], flush=True)
    return dict(sample=name, group=row["group"], adapter_3p=row["adapter_3p"], decision=row["decision"],
                structure_01b=row["structure_01b"], raw=raw, untrimmed=missed,
                adapter_reads=matched, too_short=f["too_short"], too_long=f["too_long"],
                eligible=eligible, fail_N=f["too_many_n"], fail_AER=failed_aer, clean=b["output"],
                adapter_pct=rate, clean_raw_pct=round(100*b["output"]/raw, 6),
                clean_eligible_pct=round(100*b["output"]/eligible, 6), mode=mode)


def main():
    rows = inputs()
    OUT.mkdir()
    if any(row["mode"] != "adapter_removed" for row in rows):
        TRIMMED.mkdir()
    for directory in [CLEAN, REPORTS]:
        directory.mkdir()
    result = list(run_samples(clean, rows, OUT, threads=True))
    write_table(OUT / "cleaning.tsv", result)
    print(f"02a 完成 {len(result)}/{len(rows)}。当前 FASTQ 尚未放行，未启动下一步。")


if __name__ == "__main__":
    main()
