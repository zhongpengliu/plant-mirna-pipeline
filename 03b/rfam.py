"""将已有的 Rfam 非 miRNA 子集整理为唯一序列编号，保留一对多标签。"""
from collections import Counter
import gzip
from pathlib import Path

from common import fasta, settings, write_table, IUPAC


def read_families(path):
    types = {}
    for line in Path(path).read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        accession, _, label = line.split("\t")
        tags = [x.strip() for x in label.split(";") if x.strip()]
        if tags[0] != "Gene" or "miRNA" in tags or accession in types:
            raise ValueError(f"请检查 Rfam 家族清单 {line}")
        category = "snoRNA" if "snoRNA" in tags else tags[1]
        types[accession] = (category, label)
    return types


def build(config, out):
    types = read_families(config["families"])
    out.mkdir()
    counts, names = Counter(), {}
    ambig = shared = 0
    seen = set()
    with gzip.open(out / "rfam.fa.gz", "xt", compresslevel=3) as dest:
        for i, (header, seq) in enumerate(fasta(config["fasta"]), 1):
            if not seq or not IUPAC.issuperset(seq) or seq in seen:
                raise ValueError(f"输入应为去重的 Rfam 核酸序列，第 {i} 条异常")
            seen.add(seq)
            # 原始标题可含多组 RFxxxxx;name，不能只保留第一组。
            families = []
            for pair in header.split(","):
                acc, name = pair.split(";", 1)
                if acc not in types or names.setdefault(acc, name) != name or acc in families:
                    raise ValueError(f"家族标签冲突 {header}")
                families.append(acc)
            counts.update(families)
            shared += len(families) > 1
            ambig += bool(set(seq) - set("ACGT"))
            dest.write(f">RFSEQ{i:07d}|{','.join(families)}\n{seq}\n")
    if counts.keys() != types.keys():
        raise ValueError(f"没有序列的家族 {types.keys() - counts.keys()}")
    write_table(out / "families.tsv", "accession name class type records",
                ((a, names[a], *types[a], counts[a]) for a in sorted(types)))
    summary = [("families", len(types)), ("sequences", len(seen)),
               ("multiple_families", shared), ("ambiguous_bases_in_sequence", ambig)]
    write_table(out / "summary.tsv", "metric count", summary)
    print(dict(summary))


if __name__ == "__main__":
    build(settings()["rfam"], Path("rfam"))
