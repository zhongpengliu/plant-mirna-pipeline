"""可选。同物种完整叶绿体 GenBank XML，单独输出，不并入核基因组。"""
from pathlib import Path
import argparse
import xml.etree.ElementTree as ET

from common import write_table, write_unique
from sequence import revcomp


def extract(feature, genome, accession):
    # GBInterval 已按转录方向排列。负链每段各自反向互补，不能重复倒序。
    parts = []
    for part in feature.findall(".//GBInterval"):
        if part.findtext("GBInterval_accession") != accession:
            raise ValueError("跨参考的分段不适用")
        start = int(part.findtext("GBInterval_from"))
        end = int(part.findtext("GBInterval_to"))
        lo, hi = sorted((start, end))
        if not 1 <= lo <= hi <= len(genome):
            raise ValueError("叶绿体坐标超界")
        seq = genome[lo - 1:hi]
        minus = part.find("GBInterval_iscomp[@value='true']") is not None
        parts.append(revcomp(seq) if minus else seq)
    return "".join(parts)


def build(path, species, out):
    record, = ET.parse(path).findall(".//GBSeq")
    title = record.findtext("GBSeq_definition")
    if record.findtext("GBSeq_organism") != species or "chloroplast" not in title.lower():
        raise ValueError("请核对物种名称与叶绿体来源")
    accession = record.findtext("GBSeq_accession-version")
    genome = record.findtext("GBSeq_sequence").upper()
    if len(genome) != int(record.findtext("GBSeq_length")):
        raise ValueError("序列长度与 GenBank 登记不符")
    out.mkdir()
    with (out / "plastid.fa").open("x") as fa:
        fa.write(f">{accession} {title}\n{genome}\n")
    features = []
    for feature in record.findall(".//GBFeature"):
        role = feature.findtext("GBFeature_key")
        if role not in {"tRNA", "rRNA"}:
            continue
        loc = feature.findtext("GBFeature_location")
        qualifiers = {q.findtext("GBQualifier_name"): q.findtext("GBQualifier_value")
                      for q in feature.findall(".//GBQualifier")}
        if "<" in loc or ">" in loc or "pseudo" in qualifiers or "pseudogene" in qualifiers:
            print("跳过不完整或假基因注释", loc)
            continue
        seq = extract(feature, genome, accession)
        # GenBank 坐标只提供注释边界。原样保留外显子拼接序列，不猜测成熟尾。
        features.append((role, qualifiers["product"], loc, seq))
    ids = {}
    for role in ("tRNA", "rRNA"):
        ids[role] = write_unique(out / f"plastid_{role}.fa", "cp" + role,
                                 (x[3] for x in features if x[0] == role))
    write_table(out / "loci.tsv", "accession role product location spliced_length sequence_id",
                ((accession, role, product, loc, len(seq), ids[role][seq])
                 for role, product, loc, seq in features))
    print(accession, len(genome), "bp", len(features), "loci",
          {k: len(v) for k, v in ids.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("xml")
    parser.add_argument("species")
    args = parser.parse_args()
    build(args.xml, args.species, Path("plastid"))
