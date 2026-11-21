"""UMI 已被提取到 read ID（umi_tools extract、bcl2fastq 第 8 字段、UMI:xxx、RX:Z:xxx）。"""
import re
from _common import adapter_fields, base_structure, modal, ramp

NAME = "umi_in_header"
DESCRIPTION = "read ID 末尾或标签里带固定长度的 ACGTN UMI"
DEFAULTS = {"min_fraction": 0.9, "min_length_consistency": 0.95}
SUPERSEDES = ("plain",)
# 下游 02 用同一组正则从 read ID 取 UMI（写入 json 的 structure.umi.header_patterns）
PATTERNS = [
    r"(?:^|\s)RX:Z:([ACGTN]+(?:[-+][ACGTN]+)?)",
    r"UMI[:=_-]([ACGTN]+(?:\+[ACGTN]+)?)",
    r"^\S*[_:]([ACGTN]{6,24}(?:\+[ACGTN]{6,24})?)(?=\s|$)",
]
STRUCTURE = base_structure("TGGAATTCTCGGGTGCCAAGG", "illumina",
                           umi={"present": True, "location": "read_header", "length": None, "extract": False,
                                "deduplicate": True, "header_patterns": PATTERNS})
_COMPILED = [re.compile(p) for p in PATTERNS]


def header_umi(header):
    """返回 (umi, 命中的正则序号) 或 (None, None)。header 不含开头的 @。"""
    for i, pattern in enumerate(_COMPILED):
        m = pattern.search(header)
        if m:
            return m.group(1), i
    return None, None


def detect(sample, params):
    umis, pattern_hits, example = [], [0] * len(PATTERNS), None
    for h in sample.headers:
        umi, idx = header_umi(h)
        if umi:
            umis.append(umi)
            pattern_hits[idx] += 1
            example = example or h
    frac = len(umis) / sample.n if sample.n else 0.0
    length, consistency = modal([len(u) for u in umis])
    score = ramp(frac, 0, params["min_fraction"]) * ramp(consistency, 0.5, params["min_length_consistency"])
    # 结构的其余部分与 plain 相同：借用标准接头定位，供 02 去接头
    _, info = sample.inserts(sample.probes())
    structure = {**({"umi": {"length": length}} if umis else {}), **adapter_fields(info)}
    return {"score": round(score, 4),
            "evidence": {"header_umi_fraction": round(frac, 4), "umi_length_mode": length,
                         "umi_length_consistency": round(consistency, 4),
                         "pattern_hits": dict(zip(PATTERNS, pattern_hits)), "example_header": example,
                         "distinct_umi_fraction": round(len(set(umis)) / len(umis), 4) if umis else 0.0},
            "structure": structure}
