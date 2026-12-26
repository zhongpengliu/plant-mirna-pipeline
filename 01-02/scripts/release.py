"""02c 只有 PASS 样本写入 Cleandata。辅助诊断无权改变放行结果。"""
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

from batch import failures_in
from fastq_io import write_table
from project import CLEAN, OUT, QC, RETENTION
from sampling import table

PUBLIC = Path("Cleandata")
LIST = Path("release.tsv")


def batch_notes(rows):
    """同批同模式比较接头与检出率，只报告差异。"""
    groups = defaultdict(list)
    for r in rows:
        if r["status"] == "PASS" and r["adapter_pct"] != "NA":
            groups[r["batch"], r["mode"]].append(r)
    for group in groups.values():
        if len(group) < 2:
            continue
        adapters = Counter(r["adapter_3p"] for r in group)
        middle = median(float(r["adapter_pct"]) for r in group)
        for r in group:
            if 2*adapters[r["adapter_3p"]] <= len(group) or abs(float(r["adapter_pct"])-middle) > 15:
                yield dict(sample=r["sample"], note="BATCH_OUTLIER")


def release_row(sample, call, raw, run, qc, audit, error, notes):
    name = sample["sample"]
    failures = []
    if call["status"] != "PASS":
        failures.append(call["reason"] if call["reason"] != "-" else "NO_APPROVED_CALL")
    if error:
        failures.append(error)
    if not failures:
        if not (raw and run and audit and qc and qc["checks"] == audit["checks"] == "PASS"
                and int(run["clean"]) == int(qc["reads"]) == int(audit["clean"]) > 0
                and int(raw["reads"]) == int(run["raw"]) == int(audit["raw"])
                and all(call[k] == run[k] for k in ("mode", "adapter_3p", "decision"))
                and (CLEAN / f"{name}.clean.fq.gz").is_file()):
            failures.append("INCOMPLETE_OR_INCONSISTENT")
        else:
            # 01a 已核实 Phred+33，02c 已逐条核对原始质量字符。高质量字符可能被误猜为 +64。
            encoding = qc.get("fastqc_encoding", "")
            for field, code in (("per_base_q", "CLEAN_BASE_QUALITY"), ("adapter_content", "CLEAN_ADAPTER_CONTENT")):
                value = qc.get(field)
                if value == "PASS":
                    continue
                if (field == "per_base_q" and value in ("WARN", "FAIL")
                        and "Illumina" in encoding and "Sanger" not in encoding
                        and float(audit.get("Q30_pct", 0)) == 100):
                    notes.append(dict(sample=name, note="FASTQC_ENCODING"))
                elif value == "WARN":
                    notes.append(dict(sample=name, note=code))
                else:
                    # 关键项缺失、未知或 FAIL 均不可放行。
                    failures.append(code)
    return dict(sample=name, group=sample["group"], replicate=sample["replicate"],
                batch=sample.get("batch") or "default", status="FAIL" if failures else "PASS",
                reason="|".join(failures) or "-", mode=call["mode"], adapter_3p=call["adapter_3p"],
                adapter_evidence=call["adapter_evidence"], decision=call["decision"],
                adapter_pct=run.get("adapter_pct","NA"), raw=raw.get("reads","NA"),
                clean=run.get("clean","NA"), yield_pct=run.get("clean_raw_pct","NA"),
                clean_fastq="-" if failures else str(PUBLIC/f"{name}.clean.fq.gz"))


def publish(samples, calls, data, checks, audits):
    raw = {r["sample"]: r for r in table(Path("01a_raw_qc/raw_qc_summary.tsv"))}
    errors = failures_in(OUT, QC, RETENTION)
    rows, notes = [], []
    for sample in samples:
        name = sample["sample"]
        rows.append(release_row(sample, calls[name], raw.get(name,{}), data.get(name,{}),
                                checks.get(name,{}), audits.get(name,{}), errors.get(name), notes))
    notes.extend(batch_notes(rows))
    if notes:
        write_table(RETENTION/"diagnostics.tsv", notes)
    PUBLIC.mkdir()
    for row in rows:
        if row["status"] == "PASS":
            dest = Path(row["clean_fastq"])
            dest.symlink_to(Path("..")/CLEAN/dest.name)
            if not dest.is_file():
                raise ValueError(f"无效输出 {dest}")
    write_table(LIST, rows)
    print("放行结果", dict(Counter(r["status"] for r in rows)), flush=True)
