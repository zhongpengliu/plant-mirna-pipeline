"""解析 GFF3。输入和差异表均为 1-based 闭区间，按转录方向排列。"""
from collections import defaultdict
from dataclasses import dataclass, field
from itertools import product


@dataclass
class Transcript:
    gene: str
    chrom: str
    strand: str
    start: int
    end: int
    exons: list = field(default_factory=list)
    cds: list = field(default_factory=list)
    scope: str = "EXON"

    def phase_error(self):
        # 首段可以是部分 CDS。后续 phase 是跨外显子密码子尚需的碱基数。
        for (a, b, phase), other in zip(self.cds, self.cds[1:]):
            if other[2] != (phase - (b - a + 1)) % 3:
                return True
        return False


def read_models(lines, lengths):
    genes, models, parts = {}, {}, defaultdict(list)
    for n, line in enumerate(lines, 1):
        if line.startswith("##FASTA"):
            break
        if line.startswith("#") or not line.strip():
            continue
        row = line.rstrip("\r\n").split("\t")
        if len(row) != 9:
            raise ValueError(f"GFF3 第 {n} 行不是 9 列")
        chrom, _, kind, a, b, _, strand, phase, text = row
        attrs = dict(token.strip().split("=", 1) for token in text.split(";") if "=" in token)
        kind = kind.lower()
        a, b = int(a), int(b)
        if not 1 <= a <= b <= lengths.get(chrom, 0):
            raise ValueError(f"GFF3 第 {n} 行染色体或坐标越界 {chrom} {a}..{b}")
        name, parent = attrs.get("ID"), attrs.get("Parent", "")
        if kind.endswith(("gene", "rna", "transcript")):
            if not name or name in genes or name in models:
                raise ValueError(f"GFF3 第 {n} 行基因或转录本 ID 缺失或重复 {name}")
            if kind.endswith("gene"):
                genes[name] = chrom, strand, a, b
            else:
                models[name] = Transcript(parent, chrom, strand, a, b)
        elif kind in ("exon", "cds") or "utr" in kind:
            for tx in parent.split(","):
                parts[tx].append((kind, a, b, phase, chrom, strand))

    unknown = parts.keys() - models.keys()
    if unknown or not models:
        raise ValueError(f"找不到转录本或分段缺少 Parent {sorted(unknown)[:5]}")
    for name, model in models.items():
        if model.gene not in genes or model.strand not in ("+", "-"):
            raise ValueError(f"{name} 的父基因或链不明确")
        chrom, strand, left, right = genes[model.gene]
        if (chrom != model.chrom or strand not in (model.strand, ".", "?")
                or not left <= model.start <= model.end <= right):
            raise ValueError(f"{name} 与 gene 的坐标或方向冲突")
        utr = []
        for kind, a, b, phase, chrom, strand in parts[name]:
            if (chrom, strand) != (model.chrom, model.strand) or not model.start <= a <= b <= model.end:
                raise ValueError(f"{name} 与 {kind} 的坐标或方向冲突")
            if kind == "exon":
                model.exons.append((a, b))
            elif kind == "cds":
                if phase not in ("0", "1", "2"):
                    raise ValueError(f"{name} 的 CDS phase 错误")
                model.cds.append((a, b, int(phase)))
            else:
                utr.append((a, b))
        if not model.exons:
            if not model.cds:
                raise ValueError(f"{name} 缺 exon 及可用 CDS")
            model.scope = "CDS_UTR_BLOCKS" if utr else "CDS_ONLY"
            for a, b in sorted(utr + [(x, y) for x, y, _ in model.cds]):
                if model.exons and a == model.exons[-1][1] + 1:
                    model.exons[-1] = (model.exons[-1][0], b)
                else:
                    model.exons.append((a, b))
        for blocks in (sorted(model.exons), sorted(model.cds)):
            if any(prev[1] >= curr[0] for prev, curr in zip(blocks, blocks[1:])):
                raise ValueError(f"{name} 有重叠 exon 或 CDS")
        for a, b, *_ in model.cds + utr:
            if not any(x <= a <= b <= y for x, y in model.exons):
                raise ValueError(f"{name} 的 CDS/UTR 超出 exon")
        model.exons.sort(reverse=model.strand == "-")
        model.cds.sort(reverse=model.strand == "-")
    return models


COMPLEMENT = bytes.maketrans(b"ACGTRYMKBDHVSWN", b"TGCAYRKMVHDBSWN")


def splice(model, genome, blocks):
    """先从正链取各段，再按 5′ 到 3′ 方向拼接。内部 CDS 段不减 phase。"""
    seq = genome[model.chrom]
    pieces = [seq[a - 1:b] for a, b, *_ in blocks]
    if model.strand == "-":
        pieces = [s.translate(COMPLEMENT)[::-1] for s in pieces]
    return b"".join(pieces)


# 标准核遗传密码。保留终止符，简并密码子标 X，末尾不足三个碱基的部分单列报告。
CODONS = {bytes(c): aa for c, aa in zip(product(b"TCAG", repeat=3),
          "FFLLSSSSYY**CC*W" "LLLLPPPPHHQQRRRR" "IIIMTTTTNNKKSSRR" "VVVVAAAADDEEGGGG")}


def translate(cds):
    return "".join(CODONS.get(cds[i:i+3], "X") for i in range(0, len(cds) - 2, 3))
