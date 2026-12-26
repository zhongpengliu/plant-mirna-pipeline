"""对照 基线 的固定接头结果。统计量按样本核对，FASTQ 解压后逐字节比较，不修改任一版本。"""
import argparse
import csv
import json
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from zipfile import ZipFile

from isal import igzip

DEST = Path("02_compare")
TABLES = [
    "samples.tsv", "01b_validation/adapters.tsv", "release.tsv",
    "01a_raw_qc/phred.tsv", "01a_raw_qc/raw_qc_summary.tsv", "01a_raw_qc/technical_sources.tsv",
    "01a_raw_qc/fastqc_modules.tsv", "01a_raw_qc/seqkit_stats.tsv",
    "01b_prediction/sampling.tsv", "01b_prediction/predictions.tsv", "01b_prediction/candidates.tsv",
    "01b_decision/boundary_tests.tsv", "01b_decision/decisions.tsv", "01b_decision/metrics.tsv",
    "01b_decision/gap_profile.tsv", "01b_decision/source_cycle.tsv",
    "01b_validation/adapter_detection.tsv", "01b_validation/library_structure.tsv",
    "01b_validation/metrics.tsv", "01b_validation/gap_profile.tsv", "01b_validation/source_cycle.tsv",
    "01b_validation/summary.tsv", "02a_clean/cleaning.tsv", "02b_clean_qc/qc_summary.tsv",
    "02b_clean_qc/fastqc_modules.tsv", "02b_clean_qc/seqkit_stats.tsv",
    "02c_retention/summary.tsv", "02c_retention/stage_summary.tsv", "02c_retention/length_retention.tsv",
    "02c_retention/cycle_quality.tsv", "02c_retention/read_fates.tsv",
]


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(filename, rows):
    with (DEST/filename).open("x") as out:
        writer = csv.DictWriter(out, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


# 只把新版新增的证据列单独列出。旧版已有的每个字段均需逐项核对。
NOTES = {
    "01b_prediction/predictions.tsv": "dnapi_flag FindAdapt phase5 phase3 reference_matches log_flag note declared requested_mode",
    "01b_prediction/candidates.tsv": "sources",
    "01b_decision/decisions.tsv": "adapter_3p adapter_evidence mode overlap error_rate blocked phase_check",
}


def normalized(rows, path):
    excluded = NOTES.get(path, "").split()
    return Counter(tuple(sorted((k,v) for k,v in r.items() if k not in excluded)) for r in rows)


def diagnostic_changes(path, old, new):
    fields = NOTES.get(path, "").split()
    if not fields:
        return
    # 表中同一样本存在多个候选时按候选次序逐个核对。
    for sample in sorted({r["sample"] for r in old+new}):
        left = [r for r in old if r["sample"] == sample]
        right = [r for r in new if r["sample"] == sample]
        for i in range(max(len(left),len(right))):
            for field in fields:
                a = left[i].get(field, "(absent)") if i < len(left) else "(absent)"
                b = right[i].get(field, "(absent)") if i < len(right) else "(absent)"
                if a != b:
                    yield dict(sample=sample, item=path, field=field, old=a, new=b)


def compare_decisions(root, cleaned):
    def indexed(path):
        return {r["sample"]: r for r in read(path)}
    path = Path("01b_validation/adapters.tsv")
    old, new = indexed(root/path), indexed(path)
    previous, published = indexed(root/"release.tsv"), indexed(Path("release.tsv"))
    baseline = indexed(root/"02a_clean/cleaning.tsv")
    rows = []
    for r in cleaned:
        name = r["sample"]
        a, b, prior, out = old[name], new[name], previous[name], published[name]
        same = (a["adapter_3p"] == b["adapter_3p"] == r["adapter_3p"] == out["adapter_3p"]
                and a["decision"] == baseline[name]["decision"] == prior["decision"]
                and b["decision"] == r["decision"] == out["decision"]
                and b["mode"] == r["mode"] == out["mode"] == "fixed_adapter"
                and prior["status"] == a["status"] == "PASS" and a["decision"] == b["decision"]
                and b["status"] == b["structure_01b"] == b["fixed_adapter"] == out["status"] == "PASS"
                and out["reason"] == "-" and int(out["clean"]) == int(r["clean"])
                and Path(out["clean_fastq"]).samefile(Path("02a_clean/cleandata")/f"{name}.clean.fq.gz")
                and (root/prior["clean_fastq"]).samefile(root/"02a_clean/cleandata"/f"{name}.clean.fq.gz"))
        rows.append(dict(sample=name, old_decision=a["decision"], new_decision=b["decision"],
                         changed=int(a["decision"] != b["decision"]), old_adapter=a["adapter_3p"],
                         new_adapter=b["adapter_3p"], mode=b["mode"], old_structure=a["structure_01b"],
                         new_structure=b["structure_01b"], B_support=b["B_support"], C_support=b["C_support"],
                         old_call=a["status"], new_call=b["status"], old_release=prior["status"],
                         new_release=out["status"], old_reason=prior["reason"], new_reason=out["reason"],
                         status="PASS" if same else "FAIL"))
    return rows


def compare_fastq(old, new, expected):
    # 同时比较全部 ID（含描述）、碱基、加号行、质量值和顺序。忽略 gzip 封装差异。
    lines_a = lines_b = offset = 0
    first = None
    with igzip.open(old, "rb") as a, igzip.open(new, "rb") as b:
        while True:
            x, y = a.read(4*1024*1024), b.read(4*1024*1024)
            if not x and not y:
                break
            if first is None and x != y:
                i = next((i for i,(u,v) in enumerate(zip(x,y)) if u != v), min(len(x), len(y)))
                first = offset+i+1
            offset += len(x)
            lines_a += x.count(b"\n")
            lines_b += y.count(b"\n")
    return dict(old_reads=lines_a//4, new_reads=lines_b//4, first_diff_byte=first or "-",
                status="PASS" if first is None and lines_a == lines_b == 4*expected else "FAIL")


def sample_files(root, row):
    name = row["sample"]
    result = []
    for stage, file, column in [("adapter", f"adapter_only/{name}.adapter.fq.gz", "adapter_reads"),
                                ("clean", f"cleandata/{name}.clean.fq.gz", "clean")]:
        path = Path("02a_clean")/file
        diff = compare_fastq(root/path, path, int(row[column]))
        result.append(dict(sample=name, stage=stage, **diff))
        print(name, stage, diff["new_reads"], diff["status"], flush=True)
    return result


def main(root):
    if root.resolve() == Path.cwd() or not (root/"02a_clean/cleaning.tsv").is_file():
        raise ValueError("请指定独立的 基线 基准目录")
    cleaned = read(Path("02a_clean/cleaning.tsv"))
    if not cleaned or any(r["mode"] != "fixed_adapter" for r in cleaned):
        raise ValueError("基线 回归仅适用于同一批普通固定接头样本")
    DEST.mkdir()
    checks, metrics, files, changes = [], [], [], []
    for path in TABLES:
        old, new = read(root/path), read(Path(path))
        left, right = normalized(old, path), normalized(new, path)
        changes.extend(diagnostic_changes(path, old, new))
        scope = NOTES.get(path, "-")
        checks.append(dict(item=path, separate_fields=scope, old_rows=len(old), new_rows=len(new),
                           old_only=sum((left-right).values()), new_only=sum((right-left).values()),
                           status="PASS" if left == right else "FAIL"))
    if changes:
        save("differences.tsv",changes)

    baseline = {r["sample"]: r for r in read(root/"02a_clean/cleaning.tsv")}
    inputs = {r["sample"]: r["fastq"].rsplit(".",2)[0] for r in read(Path("samples.tsv"))}
    if sorted(baseline) != sorted(inputs) or sorted(inputs) != sorted(r["sample"] for r in cleaned):
        raise ValueError("两版处理的样本名或数量不一致")
    for row in cleaned:
        s = row["sample"]
        for field in "raw untrimmed adapter_reads too_short too_long eligible fail_N fail_AER clean".split():
            a, b = int(baseline[s][field]), int(row[field])
            metrics.append(dict(sample=s, metric=field, old=a, new=b, delta=b-a, status="PASS" if a==b else "FAIL"))
        for part in ("adapter", "filter"):
            path = Path(f"02a_clean/cutadapt/{s}.{part}.cutadapt.json")
            same = json.loads((root/path).read_text()) == json.loads(path.read_text())
            files.append(dict(sample=s, item=path.name, scope="all JSON fields", status="PASS" if same else "FAIL"))
        for folder, stem in [("01a_raw_qc", inputs[s]), ("02b_clean_qc", s+".clean")]:
            path = Path(folder)/"fastqc"/f"{stem}_fastqc.zip"
            member = f"{stem}_fastqc/fastqc_data.txt"
            with ZipFile(root/path) as a, ZipFile(path) as b:
                same = a.read(member) == b.read(member)
            files.append(dict(sample=s, item=str(path), scope="full fastqc_data.txt", status="PASS" if same else "FAIL"))
    decisions = compare_decisions(root, cleaned)
    save("decisions.tsv", decisions)
    save("tables.tsv", checks)
    save("counts.tsv", metrics)
    save("reports.tsv", files)
    fastqs = []
    with ThreadPoolExecutor(4) as pool:
        jobs = [pool.submit(sample_files, root, row) for row in cleaned]
        for job in jobs:
            fastqs.extend(job.result())
    save("fastq.tsv", fastqs)
    failures = sum(r["status"] != "PASS" for r in checks + metrics + files + fastqs + decisions)
    if failures:
        raise SystemExit(f"发现 {failures} 项差异，查看 02_compare 下的明细表")
    print("接头、文库模式、决定和放行结果均一致，新增证据单列 differences.tsv")
    print(f"{len(checks)} 张表的可比字段、{len(metrics)} 项去向、{len(files)} 份软件报告的可比内容及 {len(fastqs)} 份 FASTQ 一致")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("reference", type=Path)
    main(parser.parse_args().reference)
