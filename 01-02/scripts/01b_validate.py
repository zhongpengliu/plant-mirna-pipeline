"""01b B / C。B 检验五个起点，单独提交的 C 仅读取已锁定的一个起点。"""
import sys
from collections import defaultdict
from batch import run_samples
from pathlib import Path

from auto_decision import documented_fixed, freeze
from boundary import choose, confirm, downstream, evaluate, locate, source_metrics
from fastq_io import write_table
from sampling import SOURCE, table
from structure import gap_type, public_names, reference_gaps, structure_call
from trial import trial

A = Path("01b_prediction")
B = Path("01b_decision")
C = Path("01b_validation")


def read_hits(sample, part, candidate):
    path = A / sample / f"{part}.fq.gz"
    sizes, hits = locate(path, candidate["anchor"])
    expected = {tuple(r[k] for k in SOURCE): int(r[part]) for r in table(A / "sampling.tsv")
                if r["sample"] == sample and int(r[part])}
    if sizes != expected:
        raise ValueError(f"{sample} {part} 集来源配额有误")
    return sizes, hits


def details(sample, part, candidate, row, sizes, hits, frozen=None):
    start = int(row["shift"]) - int(candidate["offset"])
    profile = []
    row.update(reference_gaps(hits, start, profile=profile))
    row["extension"] = downstream(hits, frozen)
    sources = []
    for key, values in source_metrics(sizes, hits, start, ord(row["prefix"][0])):
        source = ("all",)*4 if key == "all" else key
        sources.append(dict(sample=sample, part=part, **dict(zip(SOURCE, source)), **values))
    return dict(source_cycle=sources, gap_profile=[dict(sample=sample, part=part, **r) for r in profile])


def source_checks(sample, candidates, data, winner):
    """按技术来源复用 B 门槛。仅明确的相反证据有否决权，小来源不单独要求通过。"""
    for j, (sizes, hits) in data.items():
        if len(sizes) < 2:
            continue
        groups = defaultdict(list)
        for hit in hits:
            groups[hit[3]].append(hit)
        for source, group in groups.items():
            if len(group) < 1000:
                continue
            rows = evaluate(group, sizes[source], candidates[j], range(-2, 3))
            for r in rows:
                if r["grade"] != "PASS":
                    continue
                a, b = winner["prefix"], r["prefix"]
                gaps = reference_gaps(group, r["shift"]-int(candidates[j]["offset"]))
                structure = gap_type(gaps)
                conflict = (not (a.startswith(b) or b.startswith(a))
                            or (structure != "STRUCTURE_UNRESOLVED" and structure != gap_type(winner)))
                yield dict(sample=sample, **dict(zip(SOURCE, source)), family=j, prefix=b,
                           reads=sizes[source], structure=structure, conflict=int(conflict))


def phase_check(pred, candidates, tested, b):
    """把 A 的间隔换算到 B 确认的起点。预测值不能代替 B 和 C 的结构证据。"""
    if pred["log_flag"] != "OK":
        return pred["log_flag"]
    for r in tested:
        if r["grade"] != "HOLD" and "FindAdapt" in candidates[r["family"]]["sources"].split("|"):
            expected = (int(pred["phase5"]), int(pred["phase3"]) + r["shift"])
            return "AGREE" if expected == (b["gap5"], b["gap3"]) else "DISAGREE"
    return "UNSUPPORTED_SEED"


def decide(pred, candidates):
    sample = pred["sample"]
    tested, data, output = [], {}, {}
    for j, candidate in enumerate(candidates):
        if candidate["anchor"] == "-":
            continue
        sizes, hits = read_hits(sample, "B", candidate)
        data[j] = sizes, hits
        metrics = evaluate(hits, sum(sizes.values()), candidate, range(-2, 3))
        tested.extend(dict(sample=sample, family=j, **m) for m in metrics)
    output["boundary_tests"] = tested
    selected = choose(tested, candidates, data)
    row, phase = None, "NA"
    if selected is None:
        reason = "conflicting_candidates" if any(t["grade"] == "PASS" for t in tested) else "no_supported_boundary"
        decision = dict(sample=sample, family="-", shift="-", prefix="-", grade="HOLD", reason=reason)
    else:
        j = selected["family"]
        decision = {key: selected[key] for key in ("sample", "family", "shift", "prefix", "grade", "reason")}
        row = selected.copy()
        output.update(details(sample, "B", candidates[j], row, *data[j]))
        output["metrics"] = [row]
        output["source_checks"] = list(source_checks(sample, candidates, data, row))
        phase = phase_check(pred, candidates, tested, row)
    decision.update(freeze(pred, row), phase_check=phase)
    if any(r["conflict"] for r in output.get("source_checks", [])):
        decision["blocked"] = "SOURCE_CONFLICT"
    output["decisions"] = [decision]
    return output


def validate(pred, candidates, decision, b, documented=False):
    sample = pred["sample"]
    output = {}
    status, structure, note = "HOLD", "FAIL", decision["reason"]
    drift, tract, labels, gap5, gap3 = "NA", "-", "-", "NA", "NA"
    if decision["blocked"] == "-":
        j = int(decision["family"])
        candidate = candidates[j]
        sizes, hits = read_hits(sample, "C", candidate)
        item, = evaluate(hits, sum(sizes.values()), candidate, [int(decision["shift"])])
        c = dict(sample=sample, family=j, **item)
        if c["prefix"] != decision["prefix"] or b["prefix"] != decision["prefix"]:
            raise ValueError(f"{sample} 候选与 B 裁决不一致")
        output.update(details(sample, "C", candidate, c, sizes, hits, b["extension"]))
        output["metrics"] = [c]
        output["trial"] = [trial(sample, A/sample/"C.fq.gz", C, decision, sum(sizes.values()))]
        status, drift = confirm(b, c)
        structure, note = structure_call(b, c, status, documented)
        gap5, gap3 = c["gap5"], c["gap3"]
        if status != "HOLD":
            tract = c["prefix"] + c["extension"]
            labels = public_names(tract)
    output["adapter_detection"] = [dict(sample=sample, DNApi=pred["DNApi"],
                                        B_prefix=decision["prefix"], B_grade=decision["grade"],
                                        C_grade=output["metrics"][0]["grade"] if "metrics" in output else "NA",
                                        max_BC_pp=drift, adapter=status, observed_tract=tract, compatible=labels)]
    # 只记录经两集验证、与声明相容的额外剪切方案。最终许可见 adapters.tsv。
    extra = "NA"
    if structure == "PASS":
        if note == "ZERO_GAP" and decision["mode"] == "fixed_adapter":
            extra = "NONE"
        elif note == "FOUR_BASE_GAPS" and decision["mode"] == "fixed_adapter_4N":
            extra = "4+4"
    output["library_structure"] = [dict(sample=sample,
                                        gap5_B=b["gap5"] if b else "NA", gap3_B=b["gap3"] if b else "NA",
                                        gap5_C=gap5, gap3_C=gap3, structure=structure, reason=note,
                                        UMI="UNKNOWN", extra_trim=extra,
                                        documented_fixed=int(documented))]
    return output


def decide_one(row):
    return decide(row["pred"], row["candidates"])


def validate_one(row):
    return validate(row["pred"], row["candidates"], row["decision"], row["metrics"],
                    row["documented"])


def main(part):
    predictions = table(A / "predictions.tsv")
    candidates = defaultdict(list)
    for r in table(A / "candidates.tsv"):
        candidates[r["sample"]].append(r)
    names = [r["sample"] for r in predictions]
    if sorted(candidates) != sorted(names):
        raise ValueError("A 集预测和候选样本不一致")
    out = B if part == "B" else C
    if part == "B":
        jobs = [dict(sample=p["sample"], pred=p, candidates=candidates[p["sample"]]) for p in predictions]
        worker, primary = decide_one, ["decisions", "metrics"]
    else:
        decisions = {r["sample"]: r for r in table(B/"decisions.tsv")}
        selected = {r["sample"]: r for r in table(B/"metrics.tsv")}
        if set(selected) != {s for s, d in decisions.items() if d["grade"] != "HOLD"}:
            raise ValueError("B 集裁决记录不完整")
        # 仅有外部声明时才需要额外来源。盲测不从预测结果推定试剂盒。
        documented = set()
        if any(p["requested_mode"] == "fixed_adapter" for p in predictions):
            documented = {r["sample"] for r in table(Path("01a_raw_qc/raw_qc_summary.tsv"))
                          if documented_fixed(r)}
        jobs = []
        for pred in predictions:
            s = pred["sample"]
            if s in decisions:
                jobs.append(dict(sample=s, pred=pred, candidates=candidates[s],
                                 decision=decisions[s], metrics=selected.get(s), documented=s in documented))
        worker, primary = validate_one, ["adapter_detection", "library_structure", "metrics", "trial"]

    tables = defaultdict(list)
    for result in run_samples(worker, jobs, out):
        for key, rows in result.items():
            tables[key].extend(rows)
    for key in primary:
        tables.setdefault(key, [])
    for key, rows in tables.items():
        write_table(out / f"{key}.tsv", rows)
    print(part, "完成", len(tables[primary[0]]), "/", len(jobs), flush=True)


def summary():
    """固定接头判定和结构判定各自保留。只列证据，不替用户选择 4N 或去重。"""
    raw = table(Path("01a_raw_qc/raw_qc_summary.tsv"))
    metrics = {r["sample"]: r for r in table(C/"metrics.tsv")} if (C/"metrics.tsv").exists() else {}
    rows = []
    successful = {x["sample"] for x in table(C/"adapter_detection.tsv")}
    raw = [r for r in raw if r["sample"] in successful]
    for r, call, lib in zip(raw, table(C/"adapter_detection.tsv"), table(C/"library_structure.tsv"), strict=True):
        name = r["sample"]
        if name != call["sample"] or name != lib["sample"]:
            raise ValueError("01a 和 01b 样本不一致")
        m = metrics.get(name, {})
        if call["C_grade"] != "NA" and not m:
            raise ValueError(f"{name} 缺少 C 集统计")
        rows.append(dict(sample=name, reads=r["reads"], raw_qc=r["review"],
                         fixed_adapter=call["adapter"], start_prefix=call["B_prefix"],
                         observed_tract=call["observed_tract"],
                         gap3_B=lib["gap3_B"], gap3_C=lib["gap3_C"], structure=lib["structure"],
                         structure_evidence=lib["reason"], UMI=lib["UMI"], extra_trim=lib["extra_trim"],
                         **{k: m.get(k, "NA") for k in
                            ["S_pct", "E_pct", "F_pct", "backgrounds", "bias_pp", "mode_pct"]},
                         max_BC_pp=call["max_BC_pp"]))
    write_table(C/"summary.tsv", rows)
    from auto_decision import decide_all
    decide_all()
    print("01b 完成。自动判定见 01b_validation/adapters.tsv，未启动清洗。")


if __name__ == "__main__":
    if sys.argv[1:] not in (["B"], ["C"]):
        raise SystemExit("请指定 B 或 C")
    required = A/"candidates.tsv" if sys.argv[1] == "B" else B/"decisions.tsv"
    if not required.is_file():
        raise SystemExit(f"缺少 {required}，请先核对上一份结果")
    (B if sys.argv[1] == "B" else C).mkdir()
    main(sys.argv[1])
    if sys.argv[1] == "C":
        summary()
