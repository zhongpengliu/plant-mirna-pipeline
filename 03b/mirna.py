"""读取植物 miRNA 来源。相同序列共用一个编号，来源和前体关系逐条保留。"""
from collections import Counter, defaultdict
from pathlib import Path
from typing import NamedTuple
import csv
import io
import re
import tarfile

from common import fasta, settings, table, write_table, write_unique, IUPAC


class Entry(NamedTuple):
    source: str
    taxon: str
    accession: str
    label: str
    family: str
    role: str
    sequence: str
    precursor: str
    link: str


def read_mirbase(config, issues, stats):
    """同物种、名称对应且成熟体完整位于前体内才建立候选联系。"""
    species = {r["prefix"]: r for r in table(config["species"])}
    precursors = defaultdict(list)
    plants = set()
    aliases = Counter()
    for role in ("hairpin", "mature"):
        for header, seq in fasta(config[role]):
            name, acc, desc = header.split(maxsplit=2)
            prefix = name.split("-")[0]
            organism = species.get(prefix)
            if not organism:
                # 数据库个别前缀与网页不同，仅接受唯一匹配的完整学名。
                matches = [r for r in species.values() if desc.startswith(r["organism"] + " ")]
                if len(matches) != 1:
                    raise ValueError(f"物种未确定 {header}")
                organism = matches[0]
                aliases[role, prefix, organism["prefix"], organism["organism"]] += 1
            stats["miRBase", role, "input"] += 1
            if organism["clade"] != "Viridiplantae":
                stats["miRBase", role, "outside_plants"] += 1
                continue
            taxon = organism["organism"]
            if not seq or not IUPAC.issuperset(seq):
                raise ValueError(f"{acc} 核酸序列无效")
            if role == "hairpin":
                precursors[name.lower()].append((acc, seq))
                # 个别同名副本用 -1、-2 等尾缀区分。
                base = re.sub(r"-\d+$", "", name.lower())
                if base != name.lower():
                    precursors[base].append((acc, seq))
                parent, link = acc, "self"
            else:
                plants.add((header, seq))
                # miRBase 的同臂多个产物可能写作 -3p.1 或 .1-3p。
                base = re.sub(r"(-[35]p(\.?\d+)?|\*)$", "", name.lower())
                base = re.sub(r"\.\d+$", "", base)
                hits = sorted({a for a, hp in precursors.get(base, []) if seq in hp})
                parent = ",".join(hits)
                link = "name_and_sequence" if hits else "unresolved"
                if not hits:
                    issues.append(("miRBase", acc, taxon, "unresolved_parent", name))
            yield Entry("miRBase", taxon, acc, name, "", role, seq, parent, link)
    for (role, old, new, taxon), n in aliases.items():
        issues.append(("miRBase", old, taxon, "species_alias", f"{role} {new} {n}"))
    if config.get("previous_plants"):
        old = set(fasta(config["previous_plants"]))
        stats["miRBase", "mature", "added_vs_previous"] = len(plants - old)
        stats["miRBase", "mature", "missing_vs_previous"] = len(old - plants)


def read_pmiren(config, issues, stats):
    """直接从同版归档的 basicinfo 表逐 ID 取三种序列。禁止按三个 FASTA 的行号拼接。"""
    seen = set()
    with tarfile.open(config["archive"], "r|gz") as source:
        for member in source:
            if not member.name.startswith("FTP_download/miRNA_info/") or not member.name.endswith("_basicinfo.tsv"):
                continue
            # tar 流不能 seek。每次只解码一个物种的小表。
            data = io.StringIO(source.extractfile(member).read().decode("utf-8-sig"))
            for row in csv.DictReader(data, delimiter="\t"):
                acc, taxon = row["PmiREN_ID"], row["Species"]
                if not acc or acc in seen:
                    raise ValueError(f"PmiREN ID 缺失或重复 {acc}")
                seen.add(acc)
                stats["PmiREN", "locus", "input"] += 1
                if taxon in config["exclude"]:
                    stats["PmiREN", "locus", "outside_plants"] += 1
                    continue
                fields = {"mature": ("Mature_Seq", "miRNA_Mature"),
                          "star": ("Star_Seq", "miRNA_Star"),
                          "hairpin": ("Precursor_Seq", "PmiREN_ID")}
                seqs = {k: row[col].strip().upper().replace("U", "T") for k, (col, _) in fields.items()}
                # 缺列、错列或数字会使整组对应关系不可靠，保留问题清单。
                invalid = [k for k, s in seqs.items() if not s or (s != "-" and not IUPAC.issuperset(s))]
                if invalid or seqs["mature"] == "-" or None in row:
                    issues.append(("PmiREN", acc, taxon, "invalid_record", ",".join(invalid) or "columns"))
                    stats["PmiREN", "locus", "quarantined"] += 1
                    continue
                parent = acc if seqs["hairpin"] != "-" else ""
                for role, seq in seqs.items():
                    label = row[fields[role][1]]
                    if seq == "-":
                        stats["PmiREN", role, "placeholder"] += 1
                        continue
                    link = "source_ID" if parent else "no_precursor"
                    if parent and seq not in seqs["hairpin"]:
                        link = "conflicting_sequence"
                        issues.append(("PmiREN", acc, taxon, link, label))
                    yield Entry("PmiREN", taxon, acc, label, row["miRNA_Family"], role,
                                seq, parent if link == "source_ID" else "", link)
    if not seen:
        raise ValueError("没有找到 PmiREN 的 basicinfo 表")


def build(config, out):
    out.mkdir()
    issues, stats = [], Counter()
    entries = list(read_mirbase(config["mirbase"], issues, stats))
    entries.extend(read_pmiren(config["pmiren"], issues, stats))
    ids = {}
    for role, prefix in [("mature", "M"), ("star", "S"), ("hairpin", "H")]:
        seqs = [r.sequence for r in entries if r.role == role]
        ids[role] = write_unique(out / f"{role}.fa", prefix, seqs)
        stats["combined", role, "unique_sequences"] = len(ids[role])
        for db in ("miRBase", "PmiREN"):
            sub = [r.sequence for r in entries if r.source == db and r.role == role]
            stats[db, role, "records"] = len(sub)
            stats[db, role, "unique_sequences"] = len(set(sub))
    write_table(out / "annotation.tsv",
                "sequence_id source taxon accession label family role precursor_accessions relationship",
                ((ids[r.role][r.sequence], *r[:6], r.precursor, r.link) for r in entries))
    write_table(out / "issues.tsv", "source accession taxon issue detail", issues)
    write_table(out / "summary.tsv", "source role metric count",
                ((*key, n) for key, n in sorted(stats.items())))
    print((out / "summary.tsv").read_text())


if __name__ == "__main__":
    build(settings(), Path("miRNA"))
