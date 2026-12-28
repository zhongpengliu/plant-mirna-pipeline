"""01b-C 结束时逐样本决定。只用本批的 A/B/C 证据、建库声明和公开接头序列。"""
from pathlib import Path

from batch import failures_in
from fastq_io import read_samples, write_table
from project import MODE, ADAPTER, MAX_LEN, OVERLAP, ERROR_RATE
from sampling import table
from structure import gap_type, strength, structure_call

A, B, C = [Path(p) for p in ("01b_prediction", "01b_decision", "01b_validation")]


def adapter_sequence(tract, prefix, declared):
    # 只用 B 已确定的起点、可观测的固定区和公开表，C 不参与选接头。
    if declared != "AUTO":
        if len(declared) < OVERLAP or not tract.startswith(declared):
            raise ValueError("DECLARED_ADAPTER_CONFLICT")
        return declared, "declared_validated"
    library = Path("references/known_adapters.fa").read_text().splitlines()[1::2]
    hits = {s for s in library if len(s) >= OVERLAP and tract.startswith(s)}
    if len(hits) == 1:
        return hits.pop(), "predicted_catalog"
    # 未收录或多解只用已验证的起点至内部锚点，避免猜测技术序列终点。
    if len(prefix) < OVERLAP or not tract.startswith(prefix):
        raise ValueError("INSUFFICIENT_FIXED_SEQUENCE")
    return prefix, "predicted_prefix"


def documented_fixed(row):
    """只接受明确的普通模式、声明的接头序列和独立来源，不能由预测器补写。"""
    return ((row.get("library_mode") or MODE) == "fixed_adapter"
            and (row.get("adapter_3p") or ADAPTER).upper() != "AUTO"
            and row.get("structure_source") in ("kit_manual", "provider"))


def freeze(pred, b):
    """B 锁定切点。结构存疑只允许 C 做固定接头试切，不能进入 02。"""
    declared, requested = pred["declared"], pred["requested_mode"]
    plan = dict(adapter_3p="-", adapter_evidence="NA", mode="-", overlap=OVERLAP,
                error_rate=ERROR_RATE, blocked="UNRESOLVED_ADAPTER", B_structure="NA")
    if not b:
        return plan
    try:
        seq, source = adapter_sequence(b["prefix"] + b["extension"], b["prefix"], declared)
    except ValueError as error:
        return dict(plan, blocked=str(error))
    plan.update(adapter_3p=seq, adapter_evidence=source)
    structure = gap_type(b)
    mode = "probe_only"
    if structure == "FOUR_BASE_GAPS" and requested == "fixed_adapter_4N":
        mode = "fixed_adapter_4N"
    elif requested != "fixed_adapter_4N" and (structure == "ZERO_GAP" or
            (requested == "fixed_adapter" and strength(b) == "SPARSE")):
        mode = "fixed_adapter"
    return dict(plan, mode=mode, B_structure=structure, blocked="-")


def decide(row, raw, summary, b, c, plan, trial, failure=""):
    name = row["sample"]
    mode = row.get("library_mode") or MODE
    declared = (row.get("adapter_3p") or ADAPTER).upper()
    result = dict(sample=name, mode=mode, adapter_3p="-", adapter_evidence="NA",
                  decision="blocked", fixed_adapter="NA", structure_01b="NA", note="-",
                  B_gap="NA", B_support="NA", B_pct="NA", C_gap="NA", C_support="NA", C_pct="NA",
                  status="FAIL", reason="-")
    result["structure_source"] = row.get("structure_source") or "NA"
    for part in ("B", "C"):
        for key in ("ref_majority", "strength", "drop_top"):
            result[part+"_"+key] = "NA"

    def stop(why):
        result["reason"] = why
        return result

    if failure:
        return stop(failure)
    if not raw:
        return stop("MISSING_RAW_QC")
    if mode == "umi":
        return stop("UNSUPPORTED_UMI")
    if row.get("structure_source") and not documented_fixed(row):
        return stop("INVALID_STRUCTURE_SOURCE")
    if mode == "adapter_removed":
        # 必须有明确的输入声明，变长或低命中率不能触发此分支。
        if declared != "AUTO":
            return stop("CONFLICTING_ADAPTER_DECLARATION")
        result.update(adapter_evidence="declared_removed", decision="adapter_removed", status="PASS")
        return result
    if mode not in ("auto", "fixed_adapter", "fixed_adapter_4N"):
        return stop("UNSUPPORTED_MODE")
    if not summary:
        return stop("MISSING_PREDICTION")
    result.update(fixed_adapter=summary["fixed_adapter"], structure_01b=summary["structure"])
    for part, metrics in [("B", b), ("C", c)]:
        if metrics:
            if int(metrics["ref_reads"]):
                result[part+"_gap"] = f"{metrics['gap5']}/{metrics['gap3']}"
                result[part+"_support"] = f"{metrics['mode_reads']}/{metrics['ref_reads']}"
                result[part+"_pct"] = metrics["mode_pct"]
                result[part+"_ref_majority"] = f"{metrics['mode_sequences']}/{metrics['ref_sequences']}"
            result[part+"_strength"] = strength(metrics)
            result[part+"_drop_top"] = metrics["drop_top"]
    if not plan:
        return stop("MISSING_PLAN")
    if plan["blocked"] != "-":
        return stop(plan["blocked"])
    if summary["fixed_adapter"] != "PASS" or not b or not c:
        return stop("UNRESOLVED_ADAPTER")
    grade, evidence = structure_call(b, c, summary["fixed_adapter"], documented_fixed(row))
    if summary["structure"] != grade or summary["structure_evidence"] != evidence:
        return stop("STRUCTURE_RECORD_MISMATCH")
    if grade != "PASS":
        return stop(evidence)
    if int(raw["min_len"]) < MAX_LEN + OVERLAP + (8 if mode=="fixed_adapter_4N" else 0):
        return stop("INSUFFICIENT_READ_LENGTH")
    seq, source = plan["adapter_3p"], plan["adapter_evidence"]
    if not summary["observed_tract"].startswith(seq) or (declared != "AUTO" and declared != seq):
        return stop("FROZEN_ADAPTER_CONFLICT")
    if not trial or trial["adapter_3p"] != seq or trial["mode"] != plan["mode"]:
        return stop("UNVERIFIED_TRIAL")
    result.update(adapter_3p=seq, adapter_evidence=source)
    notes = []
    if source == "predicted_prefix":
        notes.append("VERIFIED_PREFIX_ONLY")
    if mode == "fixed_adapter_4N":
        if evidence != "FOUR_BASE_GAPS":
            return stop("FOUR_N_CONFLICT")
        decision = "confirmed_4N"
    else:
        if evidence == "FOUR_BASE_GAPS":
            return stop("SUSPECT_4N_OR_UMI")
        if evidence != "ZERO_GAP":
            return stop("STRUCTURE_UNRESOLVED")
        mode = "fixed_adapter"
        sparse = "SPARSE" in (strength(b), strength(c))
        decision = "documented_fixed_bc" if sparse else "auto_fixed_bc"
        if sparse:
            notes.append("SPARSE_REFERENCE")
    if mode != plan["mode"]:
        return stop("FROZEN_MODE_CONFLICT")
    result.update(mode=mode, decision=decision, status="PASS", note="|".join(notes) or "-")
    return result


def decide_all():
    def index(path):
        return {r["sample"]: r for r in table(path)}
    raw = index(Path("01a_raw_qc/raw_qc_summary.tsv"))
    calls = index(C/"summary.tsv")
    b, c = index(B/"metrics.tsv"), index(C/"metrics.tsv")
    plans, trials = index(B/"decisions.tsv"), index(C/"trial.tsv")
    failures = failures_in("01a_raw_qc", A, B, C)
    decisions = []
    for row in read_samples():
        s = row["sample"]
        decision = decide(row, raw.get(s), calls.get(s), b.get(s), c.get(s),
                          plans.get(s), trials.get(s), failures.get(s))
        decisions.append(decision)
        print(s, decision["status"], decision["decision"], decision["reason"])
    write_table(C/"adapters.tsv", decisions)
