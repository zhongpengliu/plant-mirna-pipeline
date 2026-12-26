"""把 01–02 已核对的小表汇总成离线报告。可用 --compare 加入独立的旧版回归，不读取 FASTQ。"""
import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

from cycle_profile import pct
from fastq_io import write_table
from project import OUT, QC, RETENTION, MIN_LEN, MAX_LEN, MAX_AER, OVERLAP, ERROR_RATE, FOCUS_LENGTHS
from sampling import table

DEST = Path("02_report")
ALL = "合计"


def combine(rows, fields, keys=()):
    """先累计分子、分母，避免把不同测序深度的百分比直接平均。"""
    totals = defaultdict(Counter)
    for row in rows:
        for sample in [ALL, row["sample"]]:
            key = (sample,) + tuple(row[k] for k in keys)
            for col in fields.split():
                if row[col] != "NA":
                    totals[key][col] += int(row[col])
    return totals


def summarize():
    releases = table(Path("release.tsv"))
    decisions = {r["sample"]:r for r in table(Path("01b_validation/adapters.tsv"))}
    if not releases or [r["sample"] for r in releases] != list(decisions):
        raise ValueError("样本清单与判定证据不一致")
    if any(r["status"] not in ("PASS", "FAIL") for r in releases):
        raise ValueError("放行清单仅允许 PASS 或 FAIL")
    names = [r["sample"] for r in releases if r["status"] == "PASS"]
    included = set(names)
    def released(path):
        return [r for r in table(path) if r["sample"] in included]

    runs = released(OUT/"cleaning.tsv")
    clean = {r["sample"]:r for r in released(QC/"qc_summary.tsv")}
    raw = {r["sample"]:r for r in released(Path("01a_raw_qc/raw_qc_summary.tsv"))}
    verified = released(RETENTION/"summary.tsv")
    if (names != [r["sample"] for r in verified] or names != [r["sample"] for r in runs]
            or included != set(raw) or included != set(clean) or any(r["checks"] != "PASS" for r in verified)):
        raise ValueError("放行清单与验收结果不一致")
    modes = {r["sample"]:r["mode"] for r in runs}
    modes[ALL] = next(iter(modes.values())) if len(set(modes.values())) == 1 else "mixed"
    fields = "raw untrimmed too_short zero_nt short_nonzero too_long eligible fail_N fail_AER clean"
    counts = combine(verified, fields)
    stages = combine(released(RETENTION/"stage_summary.tsv"), "reads bases Q_ge30 probe_hits", ["stage"])
    bylen = combine(released(RETENTION/"length_retention.tsv"), "insert_reads eligible clean fail_N fail_AER", ["length"])
    profile = released(RETENTION/"cycle_quality.tsv")
    # 仅在 02c 指定了可见的额外关注位置时显示该位，无需为不同批次改报告。
    focus = next((int(r["length"][2:])-1 for r in profile if r["length"].startswith("ge")), None)
    cycles = [r for r in profile if r["source"]=="all" and r["length"]=="all"]
    bycycle = combine(cycles, "reads Q_lt20 N Q_ge30", ["stage","cycle"])
    lengths, summary, quality = [], [], []
    for (s,k), b in bylen.items():
        lengths.append(dict(sample=s, length=int(k), **b, retention_pct=pct(b["clean"], b["eligible"])))
    for (s,stage,pos), b in bycycle.items():
        quality.append(dict(sample=s, stage=stage, cycle=int(pos), **b,
                            Q_lt20_pct=pct(b["Q_lt20"], b["reads"]), N_pct=pct(b["N"], b["reads"])))
    for s in ([ALL]+names if names else []):
        c = counts[s,]
        a, b = stages[s,"raw"], stages[s,"clean"]
        if s != ALL and (clean[s]["checks"] != "PASS" or int(clean[s]["reads"]) != c["clean"]):
            raise ValueError(f"{s} 清洗后计数未通过")
        if (c["raw"] != a["reads"] or c["clean"] != b["reads"] or c["eligible"] != stages[s,"eligible"]["reads"] or
                c["raw"] != sum(c[k] for k in ("untrimmed","too_short","too_long","fail_N","fail_AER","clean"))
                or c["too_short"] != c["zero_nt"] + c["short_nonzero"]):
            raise ValueError(f"{s} 原始、过滤或长度计数不符")
        matched = c["raw"] - c["untrimmed"]
        has_adapter = modes[s] != "adapter_removed" and not (s == ALL and "adapter_removed" in modes.values())
        summary.append(dict(sample=s, **c, adapter_reads=matched if has_adapter else "NA",
                            adapter_pct=pct(matched,c["raw"]) if has_adapter else "NA",
                            yield_pct=pct(c["clean"],c["raw"]), retention_pct=pct(c["clean"],c["eligible"]),
                            raw_Q30_pct=pct(a["Q_ge30"],a["bases"]), Q30_pct=pct(b["Q_ge30"],b["bases"]),
                            probe_hits=b["probe_hits"] if has_adapter else "NA"))
    samples = []
    for r in runs:
        name = r["sample"]
        samples.append(dict(sample=name, group=r["group"], adapter=r["adapter_3p"], decision=r["decision"],
                            structure=r["structure_01b"], min_len=clean[name]["min_len"],
                            max_len=clean[name]["max_len"], n_bases=clean[name]["N_bases"]))
    return dict(summary=summary, lengths=lengths, quality=quality, samples=samples, focus=focus,
                releases=releases, decisions=list(decisions.values()), mode=modes[ALL],
                focus_lengths=FOCUS_LENGTHS, diagnostics=(RETENTION/"diagnostics.tsv").exists(),
                multiqc=[(p/"multiqc/multiqc_report.html").exists()
                                                    for p in (Path("01a_raw_qc"),QC)])


def main(compare):
    data = summarize()
    data["predictions"] = table(Path("01b_prediction/predictions.tsv"))
    data["plans"] = table(Path("01b_decision/decisions.tsv"))
    data["trials"] = table(Path("01b_validation/trial.tsv"))
    data.update(low=MIN_LEN, high=MAX_LEN, aer=MAX_AER, overlap=OVERLAP, error=ERROR_RATE)
    if compare:
        folder = Path("02_compare")
        data["compare"] = {k:table(folder/f"{k}.tsv") for k in ("tables","counts","reports","fastq")}
        comparison = data["compare"]
        data["decision_changes"] = table(folder/"decisions.tsv")
        names = {s["sample"] for s in data["samples"]}
        if (len(data["decision_changes"]) != len(names)
                or {r["sample"] for r in data["decision_changes"]} != names
                or not comparison["tables"] or len(comparison["counts"]) != len(names)*9 or
                len(comparison["reports"]) != len(names)*4 or len(comparison["fastq"]) != len(names)*2 or
                any({r["sample"] for r in comparison[k]} != names for k in ("counts","reports","fastq"))):
            raise ValueError("回归比较表不完整，不能给出结论")
    template = Path(__file__).with_name("report.html.in").read_text()
    payload = json.dumps(data, ensure_ascii=False, separators=(",",":")).replace("<", r"\u003c")
    DEST.mkdir()
    for name in ("summary", "lengths", "quality"):
        write_table(DEST/f"{name}.tsv", data[name])
    with (DEST/"index.html").open("x") as f:
        f.write(template.replace("__DATA__", payload))
    print("报告位于 02_report/index.html。本流程止于 02。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--compare", action="store_true", help="载入 optional/compare.slurm 已生成的对照表")
    main(parser.parse_args().compare)
