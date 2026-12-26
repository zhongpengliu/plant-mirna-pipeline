"""逐条检查清洗结果。只读原始与 02a FASTQ，独立复算 N、AER 和长度去向。"""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
from batch import run_samples
from release import LIST, PUBLIC, publish
from contextlib import ExitStack

import dnaio

from cycle_profile import Profile, pct
from fastq_io import RAW, origin, read_samples, write_table
from project import OUT, CLEAN, TRIMMED, QC, RETENTION, MIN_LEN, MAX_LEN, MAX_AER
from sampling import table

ERROR = {chr(q+33): 10**(-q/10) for q in range(94)}
REASONS = ("untrimmed", "too_short", "too_long", "fail_N", "fail_AER", "clean")


def reason(insert):
    if insert is None:
        return "untrimmed"
    if len(insert) < MIN_LEN:
        return "too_short"
    if len(insert) > MAX_LEN:
        return "too_long"
    if "N" in insert.sequence.upper():
        return "fail_N"
    aer = sum(map(ERROR.__getitem__, insert.qualities)) / len(insert)
    return "fail_AER" if aer > MAX_AER else "clean"


class Subset:
    """Cutadapt 保持输入顺序。每个子集同时只读一条记录。"""
    def __init__(self, records):
        self.records = iter(records)
        self.head = next(self.records, None)

    def take(self, raw):
        r = self.head
        if r is None or r.name != raw.name:
            return None
        self.head = next(self.records, None)
        return r


def audit(row, focus=None):
    name, mode = row["sample"], row["mode"]
    stages = {k: Profile() for k in ("raw", "eligible", "clean")}
    outcomes = defaultdict(Counter)
    totals, fates = Counter(), Counter()
    probe = row["adapter_3p"][:12] if mode != "adapter_removed" else ""
    residual = 0
    with ExitStack() as stack:
        def stream(path):
            return stack.enter_context(dnaio.open(path, open_threads=0))
        raw = stream(RAW / row["fastq"])
        before = None if mode == "adapter_removed" else Subset(stream(TRIMMED / f"{name}.adapter.fq.gz"))
        final = Subset(stream(CLEAN / f"{name}.clean.fq.gz"))
        for r in raw:
            src = ":".join(origin(b"@"+r.name.encode()))
            stages["raw"].add(src, r)
            insert = before.take(r) if before else r
            if before and insert is not None:
                if not r.sequence.startswith(insert.sequence) or not r.qualities.startswith(insert.qualities):
                    raise ValueError(f"{name} {r.name} 第一轮改变了保留部分的序列或质量")
                if mode == "fixed_adapter_4N":
                    insert = insert[4:-4]
            fate = reason(insert)
            kept = final.take(r)
            if (kept is not None) != (fate == "clean"):
                raise ValueError(f"{name} {r.name} 实际去向与复算不符")
            size = len(insert) if insert is not None else -1
            totals[fate] += 1
            fates[src, size, fate] += 1
            if insert is not None:
                outcomes[size][fate] += 1
                if MIN_LEN <= size <= MAX_LEN:
                    stages["eligible"].add(src, insert)
            if kept is not None:
                if kept.sequence != insert.sequence or kept.qualities != insert.qualities:
                    raise ValueError(f"{name} {r.name} 最终序列或质量与实际插入不符")
                stages["clean"].add(src, kept)
                if probe and probe in kept.sequence:
                    residual += 1
        if final.head is not None or (before and before.head is not None):
            raise ValueError(f"{name} 中间或最终 FASTQ 存在未配对的记录")

    if sum(totals.values()) != int(row["raw"]) or any(totals[k] != int(row[k]) for k in REASONS):
        raise ValueError(f"{name} 逐条复核与 02a 统计不符 {totals}")
    lengths = []
    for size in sorted(set(outcomes) | set(range(MIN_LEN, MAX_LEN+1))):
        counts = outcomes[size]
        n = sum(counts.values())
        eligible = n if MIN_LEN <= size <= MAX_LEN else 0
        lengths.append(dict(sample=name, length=size, insert_reads=n, eligible=eligible,
                            fail_N=counts["fail_N"], fail_AER=counts["fail_AER"],
                            clean=counts["clean"], retention_pct=pct(counts["clean"], eligible)))
    quality, summary = [], []
    for stage, profile in stages.items():
        cycles, total = profile.export(name, stage, focus)
        quality.extend(cycles)
        count = residual if probe and stage == "clean" else "NA"
        total.update(probe_hits=count, probe_pct=pct(count, total["reads"]) if count != "NA" else "NA")
        summary.append(dict(sample=name, stage=stage, **total))
    grouped = [dict(sample=name, source=src, insert_length=size, result=fate, reads=n)
               for (src, size, fate), n in sorted(fates.items())]
    zero = outcomes[0]["too_short"]
    result = dict(sample=name, raw=row["raw"], **{k: totals[k] for k in REASONS},
                  zero_nt=zero, short_nonzero=totals["too_short"]-zero, eligible=row["eligible"],
                  yield_pct=pct(totals["clean"], row["raw"]), retention_pct=pct(totals["clean"], row["eligible"]),
                  Q30_pct=summary[-1]["Q_ge30_pct"], probe_hits=summary[-1]["probe_hits"], checks="PASS")
    print(name, row["raw"], "条逐条核对通过", flush=True)
    return dict(length_retention=lengths, stage_summary=summary, cycle_quality=quality,
                read_fates=grouped, summary=[result])


def check_one(row):
    if row["clean"] != row["qc_reads"] or row["qc_checks"] != "PASS":
        raise ValueError("02b 计数与 02a 不一致")
    try:
        return audit(row, row["focus"])
    except (dnaio.exceptions.FileFormatError, dnaio.exceptions.UnknownFileFormat) as err:
        raise ValueError(f"FASTQ 解析失败 {err}") from err


def main(focus):
    for dest in (RETENTION, PUBLIC, LIST):
        if dest.exists() or dest.is_symlink():
            raise FileExistsError(f"已有输出 {dest}，停止以保护旧结果")
    samples = read_samples()
    def index(path):
        rows = table(path)
        result = {r["sample"]: r for r in rows}
        if len(rows) != len(result):
            raise ValueError(f"重复样本 {path}")
        return result

    calls = index(Path("01b_validation/adapters.tsv"))
    data = index(OUT/"cleaning.tsv")
    checks = index(QC/"qc_summary.tsv")
    if list(calls) != [r["sample"] for r in samples] or not checks.keys() <= data.keys() <= calls.keys():
        raise ValueError("样本表与 01b 或 02 的记录不一致")
    jobs = []
    for sample in samples:
        name = sample["sample"]
        if name in checks and calls[name]["status"] == "PASS":
            qc = checks[name]
            jobs.append(dict(data[name], fastq=sample["fastq"], qc_reads=qc["reads"],
                             qc_checks=qc["checks"], focus=focus))
    RETENTION.mkdir()
    tables = defaultdict(list)
    for result in run_samples(check_one, jobs, RETENTION):
        for key, rows in result.items():
            tables[key].extend(rows)
    for key in ("length_retention","stage_summary","cycle_quality","read_fates","summary"):
        write_table(RETENTION / f"{key}.tsv", tables[key])
    publish(samples, calls, data, checks, {r["sample"]:r for r in tables["summary"]})
    print("02c 完成，查看 release.tsv。未启动下游。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--focus-cycle", type=int, help="可选，额外统计覆盖指定位置及其后一位的同一批 reads")
    focus = parser.parse_args().focus_cycle
    if focus is not None and focus < 1:
        parser.error("位置从 1 开始")
    main(focus)
