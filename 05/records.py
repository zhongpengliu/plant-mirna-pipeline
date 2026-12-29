"""05 的共用输入与坐标约定。沿用 04 的 FASTA 索引读取、臂和表格格式。"""
from collections import defaultdict
from pathlib import Path
import sys
from typing import NamedTuple

DISCOVERY = Path("../04")
REFERENCE = Path("../03a/01_genome")
sys.path.append(str(Path(__file__).resolve().parents[1] / "04"))
from readers import Arm, Genome, dna, table
from collect import write
sys.path.append(str(Path(__file__).resolve().parents[1] / "03a"))
from genome import te_path


def join(values):
    return ",".join(sorted(set(values)))


def arm(row, name):
    return Arm(int(row[name+"_start"]), int(row[name+"_end"]), dna(row[name+"_seq"]))


class Pair(NamedTuple):
    chrom: str
    strand: str
    p5: Arm
    p3: Arm

    def bounds(self):
        return min(self.p5.start, self.p3.start), max(self.p5.end, self.p3.end)

    def fields(self):
        return [self.chrom, self.strand, *self.p5, *self.p3]


def pair(row, first="5p", second="3p"):
    """按转录方向归一。5p 表示前体先出现的一臂，不指定成熟体。"""
    low, high = sorted((arm(row, first), arm(row, second)))
    strand = row["strand"]
    if strand not in ("+", "-") or low.end >= high.start:
        raise ValueError(("链或双臂坐标异常", row))
    a, b = (low, high) if strand == "+" else (high, low)
    return Pair(row["chrom"], strand, a, b)


def members(path=Path("05a/sources.tsv")):
    groups = defaultdict(list)
    for row in table(path):
        groups[pair(row)].append(row)
    return groups


def pre_bounds(row):
    return int(row["pre_start"]), int(row["pre_end"])


PAIR_FIELDS = "chrom strand 5p_start 5p_end 5p_seq 3p_start 3p_end 3p_seq"
