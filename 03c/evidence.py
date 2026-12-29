"""03c 只描述匹配证据。坐标传入时为 1-based 闭区间，不据此确定生物发生途径。"""
from collections import defaultdict
from dataclasses import dataclass
from itertools import accumulate
from pathlib import Path
import re
import sys

DB = Path(__file__).resolve().parents[1] / "03b"
sys.path.insert(0, str(DB))
from common import fasta, table, write_table
from sequence import revcomp
sys.path.insert(0, str(DB.parent / "03a"))
from genome import te_path


def join(items):
    return ",".join(sorted(items))


@dataclass(frozen=True)
class Transcript:
    library: str
    kind: str
    length: int
    body: int
    breaks: tuple = ()

    def describe(self, start, end):
        if not 1 <= start <= end <= self.length:
            raise ValueError(f"RNA 参考坐标越界 {start}..{end} / {self.length}")
        loc = "5p" if start == 1 else "3p" if end == self.length else "internal"
        tail = max(0, end - self.body)
        splice = any(start <= point < end for point in self.breaks)
        return (self.library + ":" + self.kind + ":" + loc
                + (f":CCA{tail}" if tail else "") + (":splice" if splice else ""))


def junctions(row):
    """计算沿 tRNA 方向的拼接点，返回拼接点左侧已有的碱基数。"""
    i, j = sorted((int(row["intron_from"]), int(row["intron_to"])))
    if not i:
        return ()
    return (i - int(row["start"]) if row["strand"] == "+" else int(row["end"]) - j,)


def plastid_junctions(location, length):
    if "join(" not in location:
        return ()
    sizes = [int(b) - int(a) + 1 for a, b in re.findall(r"(\d+)\.\.(\d+)", location)]
    if location.startswith("complement("):
        sizes.reverse()
    if sum(sizes) != length:
        raise ValueError(f"无法核对叶绿体拼接位置 {location}")
    return tuple(accumulate(sizes[:-1]))


def plastid_accession(db=DB):
    """03b 的清单必须完整。未选择叶绿体时返回 None，不能把清单损坏当作未选择。"""
    rows = list(table(db / "check/databases.tsv"))
    versions = {r["role"]: r["version"] for r in rows}
    core = {"mature", "star", "hairpin", "Rfam", "tRNA", "rRNA"}
    if len(versions) != len(rows) or set(versions) not in (core, core | {"cp_tRNA", "cp_rRNA"}):
        raise ValueError("03b 数据库清单缺项、重复或包含未知参考")
    if "cp_tRNA" not in versions:
        return None
    accession = versions["cp_tRNA"]
    with (db / "plastid/plastid.fa").open() as genome:
        header = genome.readline().split()
    if (not accession or accession != versions["cp_rRNA"] or header[:1] != [">" + accession]
            or {r["accession"] for r in table(db / "plastid/loci.tsv")} != {accession}):
        raise ValueError("03b 叶绿体参考、位点和清单的版本不一致")
    return accession


def references(db=DB):
    """同一 tRNA 可有多个基因位点，保留不同的分型、剪接和补尾可能。"""
    models = defaultdict(set)
    body = dict(fasta(db / "tRNA/spliced.fa"))
    mature = dict(fasta(db / "tRNA/species_tRNA.fa"))
    for r in table(db / "tRNA/loci.tsv"):
        key = r["sequence_id"]
        if key:
            seq = body[r["spliced_id"]]
            if seq + "CCA" * int(r["cca_added"]) != mature[key]:
                raise ValueError(f"补尾记录与序列不一致 {key}")
            models[key].add(Transcript("tRNA", r["type"] + "-" + r["anticodon"],
                                       len(mature[key]), len(seq), junctions(r)))
    for r in table(db / "rRNA/loci.tsv"):
        if r["sequence_id"]:
            n = int(r["length"])
            models[r["sequence_id"]].add(Transcript("rRNA", r["type"], n, n))
    plastid = plastid_accession(db)
    if plastid:
        for r in table(db / "plastid/loci.tsv"):
            n = int(r["spliced_length"])
            models[r["sequence_id"]].add(Transcript("cp_" + r["role"], r["product"], n, n,
                                                    plastid_junctions(r["location"], n)))
    families = {r["accession"]: r["class"] + "/" + r["accession"]
                for r in table(db / "rfam/families.tsv")}
    return dict(models), families, plastid


def te_mask(folder):
    """每个基因组碱基记录是否在 TE 注释内。重叠的多条注释只计一遍。"""
    path = te_path(folder)
    if path is None:
        return None
    mask = {}
    with (folder / "genome.fa.fai").open() as data:
        for line in data:
            name, length, *_ = line.split("\t")
            mask[name] = bytearray(int(length))
    with path.open() as data:
        for line in data:
            if line.startswith("#") or not line.strip():
                continue
            name, _, _, a, b, *_ = line.split("\t", 5)
            left, right = int(a) - 1, int(b)
            if not 0 <= left < right <= len(mask[name]):
                raise ValueError(f"TE 坐标越界 {name} {a} {b}")
            mask[name][left:right] = b"\x01" * (right - left)
    return mask
