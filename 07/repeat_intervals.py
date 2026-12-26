"""07d 读取重复家族库，按核基因组坐标将重复注释与候选臂相交。"""
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from functools import lru_cache
import re
from urllib.parse import unquote


def library(path):
    """只需要 FASTA 的家族 ID 和原始类别，不将小 RNA 比对到共识序列。"""
    families = {}
    name = None
    has_bases = False
    with path.open() as f:
        for line in f:
            if not line.strip():
                continue
            if line.startswith(">"):
                if name and not has_bases:
                    raise ValueError(f"家族 {name} 序列为空")
                token = line[1:].split()
                name, _, label = (token[0] if token else "").partition("#")
                if not name or name in families:
                    raise ValueError(f"重复家族 ID 为空或重复 {name}")
                families[name] = label
                has_bases = False
            elif name is None:
                raise ValueError("缺少 FASTA 标题")
            else:
                has_bases = True
    if not has_bases:
        raise ValueError("家族库为空或末条序列缺失")
    return families


def category(label):
    # 保守识别大类。保留原始拼写，未识别标签不推定为 TE。
    group = label.split("/")[0].upper()
    if group in {"LTR", "LINE", "SINE", "DNA", "RC", "TIR", "MITE", "HELITRON",
                 "DIRS", "PLE", "MAVERICK", "RETROPOSON", "NON-LTR"}:
        return "te"
    if group in {"UNKNOWN", "UNCLASSIFIED"}:
        return "unknown"
    if group in {"SIMPLE_REPEAT", "LOW_COMPLEXITY", "TANDEM_REPEAT", "SSR"}:
        return "simple"
    if group in {"SATELLITE", "TRNA", "RRNA", "SNRNA", "SCRNA", "SRPRNA", "RNA", "SNORNA"}:
        return "other"
    return "unresolved"


target = re.compile(r'(?:^|;)\s*Target(?:\s*=\s*|\s+)"?([^"\s;]+)')
name_tag = re.compile(r'(?:^|;)\s*Name=([^;]+)')
class_tag = re.compile(r'(?:^|;)\s*(?:Classification|Class)=([^;]+)', re.I)


def attributes(text):
    # RepeatMasker GFF2 的 Target "Motif:..." 和 GFF3 的 Target / Name。
    hit = target.search(text) or name_tag.search(text)
    token = unquote(hit[1].strip()).removeprefix("Motif:") if hit else ""
    family, _, inline = token.partition("#")
    field = class_tag.search(text)
    label = unquote(field[1].strip()) if field else inline
    if inline and label.lower() != inline.lower():
        raise ValueError(f"GFF 家族分类冲突 {family} {inline} {label}")
    if any(c in family+label for c in "\r\n\t"):
        raise ValueError("GFF 家族或分类含控制字符")
    return family, label


def classify(family, direct, families):
    from_fa = families.get(family, "")
    if from_fa and direct and from_fa.lower() != direct.lower():
        raise ValueError(f"家族库与 GFF 分类冲突 {family} {from_fa} {direct}")
    label = from_fa or direct
    source = "both" if from_fa and direct else "fasta" if from_fa else "gff" if direct else "missing"
    return label, category(label), source


def intersect(gff, lengths, arms, families):
    """流式扫描未压缩 GFF。只保留与候选臂相交的记录。坐标均为 1-based 闭区间。"""
    by_chrom = defaultdict(list)
    for arm in arms:
        by_chrom[arm["chrom"]].append((int(arm["start"]), int(arm["end"]),
                                      arm["duplex_id"], arm["arm"]))
    for values in by_chrom.values():
        values.sort()
    starts = {c:[r[0] for r in v] for c,v in by_chrom.items()}
    width = max(int(r["end"])-int(r["start"])+1 for r in arms)
    hits, counts = defaultdict(list), Counter()

    @lru_cache(maxsize=65536)
    def resolve(name, label):
        return (name, *classify(name, label, families))

    with gff.open() as f:
        for number,line in enumerate(f, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            chrom, _, _, a, b, _, strand, _, attrs = line.rstrip("\r\n").split("\t")
            left, right = int(a), int(b)
            if not 1 <= left <= right <= lengths.get(chrom, 0):
                raise ValueError(f"GFF 第 {number} 行超出参考范围")
            family, label, group, source = key = resolve(*attributes(attrs))
            counts[key] += 1
            if chrom not in starts:
                continue
            i = bisect_left(starts[chrom], left-width+1)
            j = bisect_right(starts[chrom], right)
            for x,y,d,side in by_chrom[chrom][i:j]:
                if y >= left:
                    hits[d,side].append(dict(gff_line=number, repeat_start=left, repeat_end=right,
                        repeat_strand=strand, family=family, label=label, group=group, source=source,
                        overlap_start=max(left,x), overlap_end=min(right,y)))
    if not counts:
        raise ValueError("重复区间文件为空")
    if families and not any(k[0] in families for k in counts):
        raise ValueError("重复库与 GFF 没有共同的家族 ID，请核实输入")
    return hits, counts
