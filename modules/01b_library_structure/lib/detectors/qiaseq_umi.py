"""QIAseq miRNA：miRNA–AACTGTAGGCACCATCAAT–12 nt UMI–其后接头。"""
from _common import base_structure, position_entropies, ramp

NAME = "qiaseq_umi"
DESCRIPTION = "QIAseq 3′ 接头之后紧跟固定长度、碱基组成接近均匀的随机 UMI"
DEFAULTS = {"adapter": "AACTGTAGGCACCATCAAT", "umi_length": 12, "min_adapter_fraction": 0.3,
            "min_umi_entropy": 0.9, "min_complete_umis": 1000}
STRUCTURE = base_structure("AACTGTAGGCACCATCAAT", "qiaseq",
                           umi={"present": True, "location": "read_3p_after_adapter", "length": 12,
                                "extract": True, "deduplicate": True})


def detect(sample, params):
    adapter = params["adapter"].upper()
    k = int(params["umi_length"])
    probe = adapter[:12]
    hits, umis = 0, []
    for s in sample.seqs:
        i = s.find(probe)
        if i < 0:
            continue
        hits += 1
        start = i + len(adapter)
        if s[i:start] == adapter and len(s) >= start + k:
            umis.append(s[start:start + k])
    frac = hits / sample.n if sample.n else 0.0
    per_pos = position_entropies(umis, range(k))
    mean_h = sum(per_pos) / k
    score = ramp(frac, 0, params["min_adapter_fraction"]) * ramp(mean_h, 0.5, params["min_umi_entropy"])
    note = None
    if hits and len(umis) < params["min_complete_umis"]:
        score = min(score, 0.5)
        note = "检出 QIAseq 接头，但读长不足以覆盖完整 UMI 的 reads 太多，无法确认 UMI；按证据不足处理"
    return {"score": round(score, 4),
            "evidence": {"adapter": adapter, "adapter_fraction": round(frac, 4),
                         "complete_umis": len(umis), "umi_length": k,
                         "umi_position_entropy": per_pos, "umi_mean_entropy": round(mean_h, 4),
                         "distinct_umi_fraction": round(len(set(umis)) / len(umis), 4) if umis else 0.0,
                         "note": note},
            "structure": {"adapter_3p": adapter, "umi": {"length": k}}}
