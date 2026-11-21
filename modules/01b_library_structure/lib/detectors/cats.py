"""Diagenode CATS：NNN–miRNA–polyA–3′接头（miRTrace 的 cats 协议）。"""
from _common import base_structure, position_entropies, ramp

NAME = "cats"
DESCRIPTION = "5′ 端 3 个随机碱基，插入片段后接 polyA 再接接头"
DEFAULTS = {"n_length": 3, "polya_min": 10, "min_polya_fraction": 0.3, "min_edge_entropy": 0.9,
            "min_insert": 15, "max_insert": 50, "adapter_after_polya": "GATCGGAAGAGCACACGTCT"}
STRUCTURE = base_structure("AAAAAAAAAA", "cats", adapter_after_polya=DEFAULTS["adapter_after_polya"],
                           trim_5p=3, poly_a=True)


def detect(sample, params):
    n = int(params["n_length"])
    polya = "A" * int(params["polya_min"])
    standard = sample.probes()
    hits, starts = 0, []
    for s in sample.seqs:
        i = s.find(polya)
        if i < 0:
            continue
        insert_len = i - n
        if not params["min_insert"] <= insert_len <= params["max_insert"]:
            continue
        # polyA 出现在标准接头之后（读穿到下游）的不算
        if any(0 <= s.find(p) < i for p in standard):
            continue
        hits += 1
        starts.append(s)
    frac = hits / sample.n if sample.n else 0.0
    edges = position_entropies(starts, range(n))
    edge_h = sum(edges) / n
    score = ramp(frac, 0, params["min_polya_fraction"]) * ramp(edge_h, 0.6, params["min_edge_entropy"])
    return {"score": round(score, 4),
            "evidence": {"n_length": n, "polya_min": int(params["polya_min"]),
                         "polya_insert_fraction": round(frac, 4), "first_positions_entropy": edges,
                         "first_positions_mean_entropy": round(edge_h, 4)},
            "structure": {"trim_5p": n, "adapter_after_polya": params["adapter_after_polya"]}}
