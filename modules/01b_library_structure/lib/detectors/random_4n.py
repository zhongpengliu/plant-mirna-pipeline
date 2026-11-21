"""NEXTflex 类：NNNN–miRNA–NNNN–3′接头（两端各 4 个随机碱基，不是 UMI，需切掉）。"""
from _common import adapter_fields, base_structure, fraction_in_window, modal, position_entropies, ramp

NAME = "random_4n"
DESCRIPTION = "插入片段两端各 n 个位置碱基近乎均匀，且插入长度整体比 small RNA 长 2n"
DEFAULTS = {"n_length": 4, "min_edge_entropy": 0.95, "plain_edge_entropy": 0.80, "min_inserts": 5000,
            "insert_window": [18, 26], "min_window_fraction": 0.4}
STRUCTURE = base_structure("TGGAATTCTCGGGTGCCAAGG", "nextflex", trim_5p=4, trim_3p_after_adapter=4)


def detect(sample, params):
    n = int(params["n_length"])
    inserts, info = sample.inserts(sample.probes())
    low, high = params["insert_window"]
    usable = [s for s in inserts if len(s) >= 2 * n + low]
    window = fraction_in_window(inserts, low + 2 * n, high + 2 * n)
    edges = position_entropies(usable, [*range(n), *range(-n, 0)])
    edge_h = sum(edges) / len(edges)
    inner = position_entropies(usable, [n])[0]
    score = ramp(edge_h, params["plain_edge_entropy"], params["min_edge_entropy"]) * \
        ramp(window, 0, params["min_window_fraction"])
    note = None
    if len(usable) < params["min_inserts"]:
        score = min(score, 0.5)
        note = f"可用插入片段 {len(usable)} 条，少于 {params['min_inserts']}，证据不足"
    peak, _ = modal([len(s) for s in inserts])
    return {"score": round(score, 4),
            "evidence": {"n_length": n, "usable_inserts": len(usable), "adapter_fraction": info["adapter_fraction"],
                         "adapter_trimmed": info["adapter_trimmed"],
                         "edge_position_entropy": edges, "edge_mean_entropy": round(edge_h, 4),
                         "first_inner_position_entropy": inner,
                         "shifted_window": [low + 2 * n, high + 2 * n], "shifted_window_fraction": round(window, 4),
                         "insert_length_peak": peak, "note": note},
            "structure": {"trim_5p": n, "trim_3p_after_adapter": n, **adapter_fields(info)}}
