#!/usr/bin/env python3
"""把 PmiREN 官方归档（FTP_download.tar.gz）整理为 06b / 09 读取的精简参考（登录节点，由 install_references.sh 调用）。

流式读取 tar（不整体解压 4 GB），只取 miRNA_info/<物种>/ 下的 mature / star / stemloop FASTA、basicinfo 与 targetGene：
  mature.fa.gz / star.fa.gz / stemloop.fa.gz   表头 ">Aof-miR156a family=MIR156 species=Asparagus_officinalis"
  species.tsv          物种目录名、前缀与各类条数（config.yaml homology.pmiren.species / exclude / prefer 用这里的名称）
  family_targets.tsv   家族在 PmiREN 中有靶基因记录 / 降解组支持的物种数（09 旁证，只作注释）
  release.tsv          版本、来源地址、归档与各文件 SHA256、条数（06b HOMOLOGY_SUMMARY 引用）
用法：build_pmiren.py --version 3.1 --archive FTP_download.tar.gz --dest DIR [--url URL]
"""
import argparse
import csv
from collections import defaultdict
import gzip
import io
from pathlib import Path
import re
import sys
import tarfile
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "scripts"))
from mirna_reference import PMIREN_RELEASES, family_key, sha256  # noqa: E402

KINDS = ("mature", "star", "stemloop")
MEMBER = re.compile(r"(?:^|/)miRNA_info/([^/]+)/[^/]+_(mature|star|stemloop)\.fa$|(?:^|/)miRNA_info/([^/]+)/[^/]+_(basicinfo\.tsv|targetGene\.txt)$")


def fasta(text):
    name = None
    for line in text.splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
        elif name and line.strip():
            yield name, line.strip().upper()
            name = None


def table(text):
    return csv.DictReader(io.StringIO(text), delimiter="\t")


def build(archive, dest):
    seqs = {k: defaultdict(list) for k in KINDS}
    families, targets = defaultdict(dict), defaultdict(list)
    with tarfile.open(archive, "r:gz") as tar:
        for member in tar:
            m = MEMBER.search(member.name) if member.isfile() else None
            if not m:
                continue
            text = tar.extractfile(member).read().decode("utf-8", "replace")
            if m.group(2):
                seqs[m.group(2)][m.group(1)] = list(fasta(text))
            elif m.group(4) == "basicinfo.tsv":
                for row in table(text):
                    for col in ("miRNA_Mature", "miRNA_Star"):
                        if row.get(col):
                            families[m.group(3)][row[col].rstrip("*")] = row.get("miRNA_Family", "")
            else:
                targets[m.group(3)] = [(r.get("miRNA_gene_ID", ""), r.get("Degradome", "NA")) for r in table(text)]
    species = sorted(seqs["mature"])
    if not species:
        sys.exit(f"归档中没有 miRNA_info/*/*_mature.fa：{archive}")
    dest.mkdir(parents=True, exist_ok=True)
    counts = {}
    for kind in KINDS:
        n = 0
        with gzip.open(dest / f"{kind}.fa.gz.part", "wt", compresslevel=6) as out:
            for sp in species:
                fam = families[sp]
                for name, seq in seqs[kind].get(sp, ()):
                    base = name.rstrip("*")
                    f = fam.get(base) or fam.get(base.replace("MIR", "miR", 1)) or ""
                    out.write(f">{name} family={f or 'NA'} species={sp}\n{seq}\n")
                    n += 1
        (dest / f"{kind}.fa.gz.part").rename(dest / f"{kind}.fa.gz")
        counts[kind] = n
    with (dest / "species.tsv").open("w") as out:
        out.write("species\tprefix\t" + "\t".join(KINDS) + "\tfamilies\ttarget_pairs\n")
        for sp in species:
            mature = seqs["mature"][sp]
            prefix = mature[0][0].split("-")[0] if mature else ""
            out.write("\t".join([sp, prefix, *(str(len(seqs[k].get(sp, ()))) for k in KINDS),
                                 str(len({families[sp].get(n, "") for n, _ in mature} - {""})),
                                 str(len(targets.get(sp, ())))]) + "\n")
    fam_species, fam_degradome, fam_pairs = defaultdict(set), defaultdict(set), defaultdict(int)
    for sp, rows in targets.items():
        for mir, degradome in rows:
            fam = families[sp].get(mir)
            if not fam:
                continue
            key = family_key(fam)
            fam_species[key].add(sp)
            fam_pairs[key] += 1
            if degradome not in ("", "NA", "0"):
                fam_degradome[key].add(sp)
    with (dest / "family_targets.tsv").open("w") as out:
        out.write("family\ttarget_species\tdegradome_species\ttarget_pairs\n")
        for key in sorted(fam_species):
            out.write(f"{key}\t{len(fam_species[key])}\t{len(fam_degradome[key])}\t{fam_pairs[key]}\n")
    counts["species"] = len(species)
    counts["families"] = len({f for sp in species for f in families[sp].values() if f})
    counts["unique_mature_sequences"] = len({s for sp in species for _, s in seqs["mature"][sp]})
    return counts


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--version", required=True)
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--dest", type=Path, required=True)
    p.add_argument("--url", default="")
    p.add_argument("--sha256", help="未登记版本时必须给出（测试或自建镜像）")
    a = p.parse_args()
    release = PMIREN_RELEASES.get(a.version, {})
    expected = a.sha256 or release.get("sha256")
    if not expected:
        sys.exit(f"PmiREN {a.version} 未在 scripts/mirna_reference.py 的 PMIREN_RELEASES 中登记，且未给 --sha256")
    actual = sha256(a.archive)
    if actual != expected:
        sys.exit(f"PmiREN 归档 SHA256 不符：{actual} ≠ {expected}（{a.archive}）；删除后重下")
    counts = build(a.archive, a.dest)
    files = ["mature.fa.gz", "star.fa.gz", "stemloop.fa.gz", "species.tsv", "family_targets.tsv"]
    rows = [("version", a.version), ("release_date", release.get("date", "")), ("source_url", a.url),
            ("archive", a.archive.name), ("archive_sha256", actual), ("archive_bytes", a.archive.stat().st_size),
            ("built", time.strftime("%Y-%m-%d %H:%M:%S %z")), *counts.items(),
            *((f"sha256:{f}", sha256(a.dest / f)) for f in files)]
    (a.dest / "release.tsv").write_text("".join(f"{k}\t{v}\n" for k, v in rows))   # 最后写：存在即表示整理完成
    print(f"PmiREN {a.version} 整理完成：{counts['species']} 个物种，{counts['mature']} 条成熟序列，"
          f"{counts['families']} 个家族 → {a.dest}")


if __name__ == "__main__":
    main()
