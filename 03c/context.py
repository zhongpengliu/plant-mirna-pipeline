"""独立核对重叠表在核基因组、叶绿体和本物种 ncRNA 上的位置。只读上游参考。"""
from collections import Counter, defaultdict
from pathlib import Path
import csv
import gzip
import re

from evidence import DB, fasta, references, revcomp, table, te_mask, write_table
from sequence import fai, fetch


def features():
    """只用 03b 的基因跨度描述位置背景。内含子与边界另看拼接参考。"""
    records = []
    for role in ("tRNA", "rRNA"):
        for r in table(DB / role / "loci.tsv"):
            tier = "main" if r["sequence_id"] else "other_candidate"
            records.append((r["chrom"], int(r["start"]), int(r["end"]), r["strand"],
                            role, r["type"], tier, r["sequence_id"]))
    if any(r["role"] == "cp_tRNA" for r in table(DB / "check/databases.tsv")):
        for r in table(DB / "plastid/loci.tsv"):
            loc = r["location"]
            parts = list(map(int, re.findall(r"\d+", loc)))
            records.append((r["accession"], min(parts), max(parts),
                            "-" if loc.startswith("complement") else "+",
                            "cp_" + r["role"], r["product"], "main", r["sequence_id"]))
    index = defaultdict(list)
    for r in records:
        for block in range(r[1]//1000, r[2]//1000 + 1):
            index[r[0], block].append(r)
    return index


def region_rows(index, mid, chrom, start, end, strand):
    candidates = set()
    for block in range(start//1000, end//1000 + 1):
        candidates.update(index.get((chrom, block), ()))
    for _, a, b, direction, role, kind, tier, key in sorted(candidates):
        if a > end or start > b:
            continue
        left, right = max(0, a-start), max(0, end-b)
        over5, over3 = (left, right) if direction == "+" else (right, left)
        yield (mid, chrom, start, end, strand, role, kind, tier, key, a, b, direction,
               "same" if strand == direction else "opposite", over5, over3)


def check_references(panel, out, writer, index):
    """按目标 ID、方向和坐标与 03b 逐项对照。整条叶绿体单列。"""
    models, _, cp = references()
    targets = {}
    if cp:
        targets[cp] = next(fasta(DB / "plastid/plastid.fa"))[1]
    with gzip.open(DB / "check/overlaps.tsv.gz", "rt") as f:
        old = Counter((r["mature_id"], r["strand"], r["target_id"], int(r["start"]), int(r["end"]))
                      for r in csv.DictReader(f, delimiter="\t"))
    cp_counts = Counter()
    rows = []
    with open("panel_map/ncrna.tsv") as f:
        for line in f:
            mid, strand, key, offset = line.split()
            start, end = int(offset)+1, int(offset)+len(panel[mid])
            if key == cp:
                seq = targets[key][start-1:end]
                if (seq if strand == "+" else revcomp(seq)) != panel[mid]:
                    raise ValueError(line)
                cp_counts[mid, strand] += 1
                writer.writerows(region_rows(index, mid, cp, start, end, strand))
            else:
                old[mid, strand, key, start, end] -= 1
                if key in models:
                    for ref in models[key]:
                        rows.append((mid, key, strand, start, end, ref.length, ref.body,
                                     ref.describe(start, end)))
    if any(old.values()):
        raise ValueError("与 03b 重叠位点不一致")
    print(len(old), "03b overlaps confirmed", cp_counts.total(), "plastid genome hits")
    write_table(out / "species.tsv", "mature_id target_id strand start end length body feature", sorted(rows))
    return cp_counts, cp


def run(out):
    genome = Path("../03a/01_genome/genome.fa")
    panel = {r["mature_id"]: r["sequence"] for r in table(DB / "check/shared.tsv")}
    idx, index = fai(genome), features()
    mask = te_mask(genome.parent)
    by_chrom = defaultdict(list)
    with open("panel_map/genome.tsv") as f:
        for line in f:
            mid, strand, chrom, offset = line.split()
            by_chrom[chrom].append((int(offset)+1, strand, mid))
    out.mkdir()
    counts = {mid: Counter() for mid in panel}
    with gzip.open(out / "regions.tsv.gz", "xt") as dest, genome.open("rb") as dna:
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        writer.writerow(("mature_id chrom start end strand library type tier target_id feature_start "
                         "feature_end feature_strand relative overhang_5p overhang_3p").split())
        cp_counts, cp = check_references(panel, out, writer, index)
        for chrom, matches in by_chrom.items():
            # 逐染色体取序，检查每个方向和坐标，避免对共享磁盘大量随机读取。
            seq = fetch(dna, idx, chrom, 1, idx[chrom][0], "+")
            for start, strand, mid in sorted(matches):
                end = start + len(panel[mid]) - 1
                segment = seq[start-1:end]
                if (segment if strand == "+" else revcomp(segment)) != panel[mid]:
                    raise ValueError(f"基因组位置不符 {mid} {chrom} {start}")
                counts[mid][strand] += 1
                if mask is not None:
                    nt = sum(mask[chrom][start-1:end])
                    counts[mid]["any"] += nt > 0
                    counts[mid]["full"] += nt == len(panel[mid])
                writer.writerows(region_rows(index, mid, chrom, start, end, strand))
    write_table(out / "placements.tsv", "mature_id plus minus te_any te_full cp_plus cp_minus",
                ((mid, r["+"], r["-"], r["any"] if mask is not None else "NA",
                  r["full"] if mask is not None else "NA", cp_counts[mid, "+"] if cp else "NA",
                  cp_counts[mid, "-"] if cp else "NA") for mid, r in counts.items()))
    print(sum(map(len, by_chrom.values())), "nuclear genome positions verified")


if __name__ == "__main__":
    run(Path("context"))
