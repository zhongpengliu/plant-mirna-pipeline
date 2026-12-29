"""09a 将实测的 S1、S2 和完整转录本统一换为短编号，保留映射。"""
import sys
from collections import Counter
from pathlib import Path
from tables import rows, save, indexed, fasta

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "03a"))
from models import read_models


def guides():
    seq = indexed(rows("../07/07a/mirna_sequences.tsv"), "sequence_id")
    scope = indexed(rows("../08/08a/eligibility.tsv"), "sequence_id")
    if seq.keys() != scope.keys():
        raise ValueError("07 和 08 的序列集合不匹配")
    selected = []
    for name, row in seq.items():
        info = scope[name]
        if any(row[k] != info[k] for k in ("sequence", "sequence_grade", "detection", "clean_total")):
            raise ValueError(f"07 和 08 不一致 {name}")
        total = int(row["clean_total"])
        if (row["sequence_grade"] not in ("S1", "S2", "S3") or total < 0 or
                row["detection"] != ("DETECTED" if total else "NOT_DETECTED")):
            raise ValueError(f"07 的序列分级或检出状态无效 {name}")
        if row["sequence_grade"] not in ("S1", "S2") or row["detection"] != "DETECTED":
            continue
        bases = row["sequence"].upper().replace("U", "T")
        if not 11 <= len(bases) <= 30 or len(bases) != int(row["length"]) or set(bases) - set("ACGT"):
            raise ValueError(f"无法安全输入 psRobot 或定位第 10/11 位，不截短 {name}")
        if info["scope"] not in ("TEST", "LOW") or int(row["clean_total"]) <= 0:
            raise ValueError(f"检出信息冲突 {name}")
        # 旧版 08a 跳过 07d 时缺这一列。未评估不等于零重叠。
        classified = info.get("classified_te_overlap", "NA")
        if classified not in ("TRUE", "FALSE", "NA"):
            raise ValueError(f"TE 注释状态无效 {name}")
        selected.append(dict(tool_id=f"M{len(selected)+1:06d}", sequence_id=name, sequence=bases,
                             grade=row["sequence_grade"], length=len(bases), scope=info["scope"],
                             clean_total=row["clean_total"], libraries=row["detected_libraries"],
                             families=row["families"], arms=row["arms"], locus_grades=row["locus_grades"],
                             te=row["te"], classified_te=classified))
    if not selected:
        raise ValueError("无检出 S1/S2")
    indexed(selected, "sequence")
    return selected


def reference(base):
    ref = indexed(rows(base / "main_reference.tsv"), "resource")
    version = ref["genes"]["version"]
    gff = Path(ref["genes"]["path_from_03a"])
    fai = Path(ref["fasta_index"]["path_from_03a"])
    if (not version.replace("_", "").replace("-", "").isalnum() or
            gff != Path("02_compare", version, "genes.gff3")):
        raise ValueError("03a 的注释版名与所选 GFF3 路径不一致")
    # 组装与注释可分别命名，FASTA 索引必须对应本次组装。
    assembly = ref["fasta_index"]["version"]
    if (not assembly.strip() or fai != Path("01_genome/genome.fa.fai") or
            ("genome" in ref and (ref["genome"]["version"] != assembly or
             Path(ref["genome"]["path_from_03a"]) != Path("01_genome/genome.fa")))):
        raise ValueError("03a 的组装与 FASTA 索引登记不符")
    return version, base / gff, base / fai


def transcripts(gff, fai, out):
    lengths = {}
    with fai.open() as f:
        for line in f:
            chrom, n, *_ = line.split()
            if chrom in lengths or int(n) <= 0:
                raise ValueError(f"FASTA 索引序列名重复或长度无效 {chrom}")
            lengths[chrom] = int(n)
    with gff.open() as f:
        models = read_models(f, lengths)
    # 03a 整体交付时再与已核实的注释规模对照，防止成套缺失转录本。
    versions = gff.parent.parent / "versions.tsv"
    if versions.exists() or versions.is_symlink():
        summary = indexed(rows(versions), "version")[gff.parent.name]
        if (len(models) != int(summary["transcripts"]) or
                len({m.gene for m in models.values()}) != int(summary["genes"]) or
                sum(len(m.exons) for m in models.values()) != int(summary["exon_segments"])):
            raise ValueError("所选 GFF3 与 03a 已核验的注释规模不符")
    with (out / "transcripts.fa").open("x") as target:
        for i, (name, seq) in enumerate(fasta(gff.parent / "transcripts.fa"), 1):
            m = models.pop(name)  # 重复或缺注释时停止
            if sum(b - a + 1 for a, b in m.exons) != len(seq) or set(seq) - set("ACGTRYSWKMBDHVN"):
                raise ValueError(f"转录本长度或碱基异常 {name}")
            if len(seq) >= 1_000_000 or i > 1_000_000:
                raise ValueError(f"超出原 psRobot 的输入保护范围 {name}")
            code = f"T{i:06d}"
            target.write(f">{code}\n")
            for pos in range(0, len(seq), 60):
                target.write(seq[pos:pos+60] + "\n")
            yield dict(tool_id=code, transcript_id=name, gene_id=m.gene, chrom=m.chrom,
                       strand=m.strand, length=len(seq), scope=m.scope,
                       exons=",".join(f"{a}-{b}" for a, b in m.exons))
    if models:
        raise ValueError(f"{len(models)} 条注释缺少转录本序列")


def main():
    out = Path("09a")
    out.mkdir()
    version, gff, fai = reference(Path("../03a"))
    query = guides()
    save(out / "mirnas.tsv", " ".join(query[0]), query)
    with (out / "mature.fa").open("x") as f:
        for q in query:
            f.write(">" + q["tool_id"] + "\n" + q["sequence"] + "\n")
    tx = list(transcripts(gff, fai, out))
    save(out / "transcripts.tsv", " ".join(tx[0]), tx)
    counts = Counter(q["grade"] + "_" + q["scope"] for q in query)
    summary = dict(reference=version, guides=len(query), **counts,
                   genes=len({r["gene_id"] for r in tx}), transcripts=len(tx),
                   cds_only=sum(r["scope"] == "CDS_ONLY" for r in tx),
                   transcript_max_nt=max(r["length"] for r in tx))
    save(out / "summary.tsv", "metric value", (dict(metric=k, value=v) for k, v in summary.items()))
    print(summary)


if __name__ == "__main__":
    main()
