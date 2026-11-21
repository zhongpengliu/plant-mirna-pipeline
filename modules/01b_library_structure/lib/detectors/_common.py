"""检测器共用的统计函数（文件名以 _ 开头，不会被当作插件加载）。

每个检测器插件是 detectors/<name>.py，必须定义：
  NAME        与文件名一致的类型名，也是 config.yaml library_structure 的取值
  DESCRIPTION 一句话说明
  DEFAULTS    该检测器的阈值默认值（config.yaml library_detection.detectors.<name> 可覆盖）
  STRUCTURE   判定为该类型时写入 library_structure.json 的默认结构参数
  detect(sample, params) -> {"score": 0–1, "evidence": {...}, "structure": {...}}
可选：
  SUPERSEDES  元组；本检测器命中（score >= min_score）时，从竞争中移除这些类型
              （例：umi_in_header 与 plain 可同时成立，header 里的 UMI 优先）。
"""
from functools import cached_property
import math
import re

BASES = "ACGT"
# 已知 3' 接头前缀 → 完整序列（只用于报告和下游默认值）
KNOWN_ADAPTERS = {
    "TGGAATTCTCGG": "TGGAATTCTCGGGTGCCAAGG",      # Illumina TruSeq small RNA / NEXTflex
    "AGATCGGAAGAGC": "AGATCGGAAGAGCACACGTCT",     # NEB / Illumina 通用
    "AACTGTAGGCAC": "AACTGTAGGCACCATCAAT",       # QIAseq miRNA
}


def base_structure(adapter_3p, mirtrace_protocol, umi=None, **extra):
    """检测器 STRUCTURE 的公共骨架：默认无 UMI、两端不切、无 polyA；extra 覆盖或补充字段。"""
    structure = {"umi": umi or {"present": False, "location": None, "length": 0, "extract": False,
                                "deduplicate": False},
                 "adapter_3p": adapter_3p, "trim_5p": 0, "trim_3p_after_adapter": 0, "poly_a": False,
                 "mirtrace_protocol": mirtrace_protocol}
    structure.update(extra)
    return structure


def adapter_fields(info):
    """把 ReadSample.inserts() 的接头信息转成 detect() 结果中的结构字段（各检测器共用）。"""
    fields = {}
    if info["dominant_probe"]:
        fields["adapter_3p"] = KNOWN_ADAPTERS.get(info["dominant_probe"], info["dominant_probe"])
        fields["adapter_probe"] = info["dominant_probe"]
    if info["adapter_trimmed"]:
        fields["adapter_trimmed"] = True
    return fields


def clamp(value, low=0.0, high=1.0):
    return max(low, min(high, value))


def ramp(value, zero, one):
    """value<=zero 得 0，value>=one 得 1，中间线性。"""
    if one == zero:
        return 1.0 if value >= one else 0.0
    return clamp((value - zero) / (one - zero))


def normalized_entropy(counts):
    """A/C/G/T 计数的 Shannon 熵，除以 log(4) 归一化到 0–1；N 不计。"""
    total = sum(counts.get(b, 0) for b in BASES)
    if not total:
        return 0.0
    h = 0.0
    for b in BASES:
        c = counts.get(b, 0)
        if c:
            p = c / total
            h -= p * math.log(p)
    return h / math.log(4)


def position_entropies(seqs, positions):
    """positions 可为负（从 3' 端计）；返回每个位置的归一化熵。"""
    result = []
    for pos in positions:
        counts = {}
        for s in seqs:
            if -len(s) <= pos < len(s):
                b = s[pos]
                counts[b] = counts.get(b, 0) + 1
        result.append(round(normalized_entropy(counts), 4))
    return result


def length_histogram(seqs):
    hist = {}
    for s in seqs:
        hist[len(s)] = hist.get(len(s), 0) + 1
    return hist


def fraction_in_window(seqs, low, high):
    if not seqs:
        return 0.0
    return sum(1 for s in seqs if low <= len(s) <= high) / len(seqs)


def modal(values):
    counts = {}
    for v in values:
        counts[v] = counts.get(v, 0) + 1
    if not counts:
        return None, 0.0
    best = max(sorted(counts), key=lambda k: counts[k])
    return best, counts[best] / len(values)


class ReadSample:
    """一个样本的抽样 reads；常用统计按需计算并缓存，供各检测器共享。"""

    def __init__(self, name, headers, seqs, declared_adapters=(), global_probes=()):
        self.name = name
        self.headers = headers
        self.seqs = seqs
        self.n = len(seqs)
        self.declared_adapters = [a.upper() for a in declared_adapters]
        self.global_probes = [p.upper() for p in global_probes]
        self._insert_cache = {}

    @cached_property
    def max_len(self):
        return max((len(s) for s in self.seqs), default=0)

    @cached_property
    def short_fraction(self):
        """短于最大读长的 reads 比例；高表示数据已去过接头。"""
        if not self.n:
            return 0.0
        return sum(1 for s in self.seqs if len(s) < self.max_len) / self.n

    def probes(self, extra=()):
        seen, out = set(), []
        for p in list(extra) + self.global_probes + [a[:12] for a in self.declared_adapters]:
            p = p.upper()
            if len(p) >= 8 and re.fullmatch(r"[ACGT]+", p) and p not in seen:
                seen.add(p)
                out.append(p)
        return out

    def inserts(self, probes, min_adapter_fraction=0.05, trimmed_short_fraction=0.5):
        """按接头前缀切出插入片段。

        返回 (inserts, info)。info: adapter_hits / dominant_probe / adapter_fraction /
        adapter_trimmed。没有接头但读长参差（已去接头）时，整条 read 当作插入片段。
        """
        key = (tuple(probes), min_adapter_fraction, trimmed_short_fraction)
        if key in self._insert_cache:
            return self._insert_cache[key]
        hits = {p: 0 for p in probes}
        positions = []
        for s in self.seqs:
            best = None
            for p in probes:
                i = s.find(p)
                if i >= 0 and (best is None or i < best[0]):
                    best = (i, p)
            if best:
                hits[best[1]] += 1
            positions.append(best)
        total_hits = sum(hits.values())
        dominant = max(hits, key=hits.get) if total_hits else None
        frac = total_hits / self.n if self.n else 0.0
        info = {"adapter_hits": hits, "dominant_probe": dominant,
                "adapter_fraction": round(frac, 4), "adapter_trimmed": False}
        if frac >= min_adapter_fraction:
            inserts = [s[:pos[0]] for s, pos in zip(self.seqs, positions) if pos]
        elif self.short_fraction >= trimmed_short_fraction:
            inserts = list(self.seqs)
            info["adapter_trimmed"] = True
        else:
            inserts = []
        info["inserts"] = len(inserts)
        self._insert_cache[key] = (inserts, info)
        return inserts, info
