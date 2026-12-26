"""03b 只核对库文件及成熟体全长重叠。不读取样本，不按命中删除序列。"""
import argparse
from collections import Counter, defaultdict
import gzip
from pathlib import Path

from common import fasta, table, settings, write_table
from sequence import revcomp


def query_index(records):
    """短前缀只加速查找，命中必须覆盖整个成熟体。"""
    width = min(12, min(map(len, records.values())))
    seeds = defaultdict(list)
    for name, seq in records.items():
        if set(seq) - set("ACGT"):
            continue
        for strand, pattern in (("+", seq), ("-", revcomp(seq))):
            seeds[pattern[:width]].append((pattern, name, strand))
    return width, seeds


def matches(target, index):
    width, seeds = index
    for i in range(len(target) - width + 1):
        possible = seeds.get(target[i:i + width])
        if possible:
            for seq, name, strand in possible:
                if target.startswith(seq, i):
                    yield name, strand, i + 1, i + len(seq)


def check_ids(path, annotation, role=None):
    """去重序列必须与来源表双向对应。"""
    records = {}
    for name, seq in fasta(path):
        if not seq or name in records:
            raise ValueError(f"{path} 序列缺失或标识重复 {name}")
        records[name] = seq
    linked = {row["sequence_id"] for row in table(annotation)
              if row["sequence_id"] and (not role or row["role"] == role)}
    if records.keys() != linked or len(set(records.values())) != len(records):
        raise ValueError(f"核对失败 {path} 与 {annotation}")
    return records


def run(out, plastid=False):
    config = settings()
    out.mkdir()
    version = config["mirbase"]["version"] + " / " + config["pmiren"]["version"]
    manifest, totals, queries = [], [], {}
    for role in ("mature", "star", "hairpin"):
        path, info = f"miRNA/{role}.fa", "miRNA/annotation.tsv"
        records = check_ids(path, info, role)
        if role == "mature":
            queries = records
        sources = "PmiREN" if role == "star" else "miRBase / PmiREN"
        release = config["pmiren"]["version"] if role == "star" else version
        manifest.append((role, sources, release, len(records), path, info))

    subjects = [
        ("Rfam", "Rfam", config["rfam"]["version"], "rfam/rfam.fa.gz", "rfam/families.tsv"),
        ("tRNA", "tRNAscan-SE", "2.0.13", "tRNA/species_tRNA.fa", "tRNA/loci.tsv"),
        ("rRNA", "Infernal / Barrnap", "1.1.5 / 0.9", "rRNA/species_rRNA.fa", "rRNA/loci.tsv"),
    ]
    if plastid:
        accession = next(table("plastid/loci.tsv"))["accession"]
        for role in ("tRNA", "rRNA"):
            subjects.append((f"cp_{role}", "GenBank", accession,
                             f"plastid/plastid_{role}.fa", "plastid/loci.tsv"))
    index = query_index(queries)
    union = defaultdict(set)
    links = defaultdict(set)
    with gzip.open(out / "overlaps.tsv.gz", "xt") as hits:
        print("library", "mature_id", "target_id", "strand", "start", "end", sep="\t", file=hits)
        for label, source, release, path, info in subjects:
            if label == "Rfam":
                targets = fasta(path)
                families = Counter({r["accession"]: int(r["records"]) for r in table(info)})
                classes = {r["accession"]: r["class"] for r in table(info)}
            else:
                role = label[3:] if label.startswith("cp_") else None
                targets = check_ids(path, info, role).items()
            found = {"+": set(), "-": set()}
            n = 0
            for n, (target, seq) in enumerate(targets, 1):
                if label == "Rfam":
                    name, accessions = target.split("|")
                    if name != f"RFSEQ{n:07d}":
                        raise ValueError(f"Rfam 序号异常 {name}")
                    families.subtract(accessions.split(","))
                for query, strand, a, b in matches(seq, index):
                    print(label, query, target, strand, a, b, sep="\t", file=hits)
                    found[strand].add(query)
                    if label == "Rfam":
                        for acc in accessions.split(","):
                            links[query, strand].add(f"{classes[acc]}/{acc}")
                    else:
                        links[query, strand].add(label)
            if label == "Rfam" and any(families.values()):
                raise ValueError("Rfam 家族记录数不一致")
            manifest.append((label, source, release, n, path, info))
            for strand, names in found.items():
                union[strand].update(names)
            totals.append((label, len(found["+"]), len(found["-"]), len(found["-"] - found["+"])))
            print(label, n, "records", totals[-1], flush=True)

    totals.append(("all", len(union["+"]), len(union["-"]), len(union["-"] - union["+"])))
    write_table(out / "databases.tsv", "role source version unique_sequences fasta annotation", manifest)
    write_table(out / "summary.tsv", "library forward reverse reverse_only", totals)
    # 不按位点数或命中次数重复统计。每个有重叠的成熟体仅一行。
    shared = sorted(union["+"] | union["-"])
    write_table(out / "shared.tsv", "mature_id sequence length forward_sources reverse_sources",
                ((q, queries[q], len(queries[q]), ",".join(sorted(links[q, "+"])),
                  ",".join(sorted(links[q, "-"]))) for q in shared))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plastid", action="store_true")
    args = parser.parse_args()
    run(Path("check"), args.plastid)
