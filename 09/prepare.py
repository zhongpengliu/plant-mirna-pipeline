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


def transcripts(gff, fai, out):
    with fai.open() as f:
        lengths = {r[0]: int(r[1]) for r in (line.split() for line in f)}
    with gff.open() as f:
        models = read_models(f, lengths)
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
    base = Path("../03a")
    ref = indexed(rows(base / "main_reference.tsv"), "resource")
    gff = base / ref["genes"]["path_from_03a"]
    fai = base / ref["fasta_index"]["path_from_03a"]
    query = guides()
    save(out / "mirnas.tsv", " ".join(query[0]), query)
    with (out / "mature.fa").open("x") as f:
        for q in query:
            f.write(">" + q["tool_id"] + "\n" + q["sequence"] + "\n")
    tx = list(transcripts(gff, fai, out))
    save(out / "transcripts.tsv", " ".join(tx[0]), tx)
    counts = Counter(q["grade"] + "_" + q["scope"] for q in query)
    summary = dict(reference=ref["genes"]["version"], guides=len(query), **counts,
                   genes=len({r["gene_id"] for r in tx}), transcripts=len(tx),
                   cds_only=sum(r["scope"] == "CDS_ONLY" for r in tx),
                   transcript_max_nt=max(r["length"] for r in tx))
    save(out / "summary.tsv", "metric value", (dict(metric=k, value=v) for k, v in summary.items()))
    print(summary)


if __name__ == "__main__":
    main()
