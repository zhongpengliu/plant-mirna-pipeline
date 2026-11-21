"""普通 TruSeq / NEB small RNA 建库：miRNA–3′接头，无 UMI、无随机碱基。"""
from _common import adapter_fields, base_structure, fraction_in_window, length_histogram, modal, ramp

NAME = "plain"
DESCRIPTION = "标准 3′ 接头直接接在插入片段后，插入长度集中在 small RNA 范围"
DEFAULTS = {"min_adapter_fraction": 0.3, "insert_window": [18, 26], "min_window_fraction": 0.4}
STRUCTURE = base_structure("TGGAATTCTCGGGTGCCAAGG", "illumina")


def detect(sample, params):
    inserts, info = sample.inserts(sample.probes())
    low, high = params["insert_window"]
    window = fraction_in_window(inserts, low, high)
    peak, _ = modal([len(s) for s in inserts])
    adapter_comp = 1.0 if info["adapter_trimmed"] else ramp(info["adapter_fraction"], 0, params["min_adapter_fraction"])
    window_comp = ramp(window, 0, params["min_window_fraction"])
    hist = length_histogram(inserts)
    return {"score": round(adapter_comp * window_comp, 4),
            "evidence": {"adapter_fraction": info["adapter_fraction"], "adapter_hits": info["adapter_hits"],
                         "adapter_trimmed": info["adapter_trimmed"], "inserts": info["inserts"],
                         "insert_window": [low, high], "insert_window_fraction": round(window, 4),
                         "insert_length_peak": peak,
                         "insert_length_top5": sorted(hist, key=hist.get, reverse=True)[:5]},
            "structure": adapter_fields(info)}
