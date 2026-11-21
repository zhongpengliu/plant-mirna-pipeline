#!/usr/bin/env python3
"""把各模型输出映射为统一状态，并给出是否必须重算的建议。

状态只描述已测试模型范围内的证据，不是对所有可能建库方案的穷尽证明。
"""
from __future__ import annotations

STATUSES = (
    "NOT_TESTED",
    "INSUFFICIENT_EVIDENCE",
    "NOT_DETECTED_WITHIN_TESTED_MODELS",
    "DETECTED",
    "CONFLICT",
)

def _strata_values(records, path):
    values = []
    for rec in records:
        cur = rec
        for key in path:
            if not isinstance(cur, dict) or key not in cur:
                cur = None
                break
            cur = cur[key]
        values.append(cur)
    return values

def header_call(per_stratum, min_agree=3, min_reads=20000):
    passed = [r["header_umi"]["passed"] for r in per_stratum]
    fracs = [r["header_umi"]["header_umi_fraction"] for r in per_stratum]
    n = [r["header_umi"]["n"] for r in per_stratum]
    if any(x < min_reads for x in n):
        return "INSUFFICIENT_EVIDENCE", "LOW", "至少一层抽样不足"
    if all(passed):
        return "DETECTED", "HIGH" if len(passed) >= min_agree else "MEDIUM", "各层均达到 header UMI 阈值"
    if any(passed) and any(not p for p in passed):
        return "CONFLICT", "LOW", f"层间不一致：fractions={fracs}"
    if max(fracs) >= 0.1:
        return "INSUFFICIENT_EVIDENCE", "LOW", f"有部分 header 模式但未过阈值：fractions={fracs}"
    return "NOT_DETECTED_WITHIN_TESTED_MODELS", "HIGH", "已测试的 header 模式比例极低"

def inline_call(per_stratum, min_reads=20000):
    passed = [r["inline_umi"]["passed"] for r in per_stratum]
    if all(r["inline_umi"]["n"] < min_reads for r in per_stratum):
        return "INSUFFICIENT_EVIDENCE", "LOW", "抽样不足"
    if all(passed):
        return "DETECTED", "HIGH", "各层均在已知 3′ 接头后检出高熵固定长度后缀"
    if any(passed):
        return "CONFLICT", "LOW", "仅部分抽样层达到 inline UMI 阈值"
    return "NOT_DETECTED_WITHIN_TESTED_MODELS", "MEDIUM", "已测试接头与 UMI 长度组合未达到阈值"

def five_prime_call(per_stratum, alignment=None, length_class=None):
    """5′ 技术碱基需要比对增益或长度分层支持；单凭 5′ 熵高不能判定。"""
    reasons = []
    align_pass = bool(alignment and alignment.get("passed"))
    length_pass = bool(length_class and length_class.get("passed"))
    if alignment and alignment.get("best_offset") is None and not alignment.get("rows"):
        reasons.append("未做参考比对")
    if align_pass:
        reasons.append(f"参考比对在 offset={alignment['best_offset']} 的映射率提高 {alignment['rate_gain']}")
    if length_pass:
        reasons.append("多峰读长支持较长一类在 5′ 多出高熵碱基")
    if align_pass and length_pass:
        return "DETECTED", "HIGH", "；".join(reasons)
    if align_pass or length_pass:
        # 单一证据源：中等置信，仍视为检出，因为会改变 5′ 起点。
        return "DETECTED", "MEDIUM", "；".join(reasons)
    if alignment and alignment.get("rows") and alignment.get("zero_offset_rate", 0) < 0.05:
        return "INSUFFICIENT_EVIDENCE", "LOW", f"参考比对整体映射过低（k=0 映射率 {alignment.get('zero_offset_rate')}），不能解释 5′ 起点"
    return "NOT_DETECTED_WITHIN_TESTED_MODELS", "MEDIUM", "在已测试偏移和长度分层模型内，未见需要去掉 5′ 技术碱基的证据"

def metadata_call(metadata):
    if not metadata:
        return "NOT_TESTED", "LOW", "未提供元数据来源"
    if metadata.get("umi_statement") == "ABSENT":
        return "NOT_TESTED", "MEDIUM", "已读材料未声明 UMI 位置/长度，不能当作无 UMI 的实验证明"
    if metadata.get("umi_statement") == "CONFIRMED":
        return "DETECTED", "HIGH", "元数据明确声明了 UMI 结构（仍须与序列证据对照）"
    return "NOT_TESTED", "LOW", metadata.get("note") or "元数据未确认 UMI"

def decide_library(sample, per_stratum, alignment, length_class, metadata, adapter_keep, min_reads=20000):
    header_s, header_c, header_r = header_call(per_stratum, min_reads=min_reads)
    inline_s, inline_c, inline_r = inline_call(per_stratum, min_reads=min_reads)
    five_s, five_c, five_r = five_prime_call(per_stratum, alignment, length_class)
    meta_s, meta_c, meta_r = metadata_call(metadata)
    features = {
        "header_umi": {"status": header_s, "confidence": header_c, "reason": header_r},
        "inline_umi_after_adapter": {"status": inline_s, "confidence": inline_c, "reason": inline_r},
        "five_prime_technical": {"status": five_s, "confidence": five_c, "reason": five_r},
        "metadata_umi": {"status": meta_s, "confidence": meta_c, "reason": meta_r},
        "adapter_3p": adapter_keep,
    }
    # 必须重算：检出可能改变 5′ 起点或把 UMI 当作插入序列的结构。
    must = False
    must_reasons = []
    if five_s == "DETECTED" and five_c in {"HIGH", "MEDIUM"}:
        must = True
        must_reasons.append("检出 5′ 技术碱基，当前 10 未裁剪 5′，切割端可能偏移")
    if inline_s == "DETECTED" and inline_c in {"HIGH", "MEDIUM"}:
        # 仅当 UMI 可能留在插入片段内（无 3′ 接头边界、或剪切后仍可能残留）才必须重算。
        # 默认：位于已识别 3′ 接头之后的 suffix 会随接头剪切去掉，不单独触发重算。
        must_reasons.append("在已识别 3′ 接头后检出高熵后缀；若正式剪切已去掉该后缀，则不因此重算 5′/切割端")
    # header UMI 不改变序列 5′，不得因检出就盲目分子去重。
    if header_s == "DETECTED":
        must_reasons.append("read ID 中检出 UMI 模式，但当前处理未提取、未去重；这不自动要求重算，禁止盲目按 UMI 去重")
    recompute = {
        "must_recompute": must,
        "affects": ["10_degradome", "11_priority"] if must else [],
        "does_not_affect": ["09_target_prediction", "11_ora_tables"],
        "reasons": must_reasons,
        "dedup_policy": "do_not_deduplicate_without_confirmed_molecular_umi_and_explicit_authorization",
    }
    return {"sample": sample, "features": features, "recompute": recompute}

def decide_project(library_decisions):
    must = any(d["recompute"]["must_recompute"] for d in library_decisions)
    reasons = [f"{d['sample']}: {'; '.join(d['recompute']['reasons'])}" for d in library_decisions if d["recompute"]["reasons"]]
    return {
        "must_recompute": must,
        "libraries_requiring_recompute": [d["sample"] for d in library_decisions if d["recompute"]["must_recompute"]],
        "reasons": reasons,
        "policy": "仅在检出将改变 5′ 起点或把技术碱基当作插入序列的结构时，才在新版本重算受影响的 10 与依赖切割端/丰度的 11 优先级；不得无证据重跑 09 或 36 张 ORA；不得盲目 UMI 去重。",
    }
