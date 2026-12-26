"""根据 tRNAscan-SE 全基因组分级生成 tRNA 参考。保留所有候选位点。"""
from collections import Counter, defaultdict
from pathlib import Path
import re

from common import fasta, write_table, write_unique
from sequence import fai, fetch


def structures(path):
    """取出 tRNAscan-SE 的预测序列和受体茎之后未配对的碱基数。"""
    result = {}
    for block in path.read_text().strip().split("\n\n"):
        lines = block.strip().splitlines()
        name = lines[0].split()[0]
        seq = next(line.split()[1].upper() for line in lines if line.startswith("Seq:"))
        shape = next(line.split()[1] for line in lines if line.startswith("Str:"))
        if name in result or len(seq) != len(shape) or "<" not in shape:
            raise ValueError(f"核对结构文件 {name}")
        result[name] = (seq, len(shape) - len(shape.rstrip(".")))
    return result


def with_cca(seq, unpaired):
    # 受体茎之后至少要容纳一个识别碱基和 CCA。茎内的 CC 不能当作尾部。
    if not seq:
        raise ValueError("空 tRNA 序列")
    return seq if unpaired >= 4 and seq.endswith("CCA") else seq + "CCA"


def exon_table(path):
    result = defaultdict(list)
    for line in path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        row = line.split("\t")
        if row[2] == "exon":
            parent = re.search(r"Parent=([^;]+)", row[8]).group(1)
            result[parent].append((int(row[3]), int(row[4])))
    return result


def splice(seq, start, end, strand, intron1, intron2, exons):
    """坐标为基因组正链闭区间，seq 已按 tRNA 方向提取。"""
    spans = [(start, end)]
    if intron1 or intron2:
        left, right = sorted((intron1, intron2))
        if not start < left <= right < end:
            raise ValueError("内含子坐标异常")
        spans = [(start, left - 1), (right + 1, end)]
    if sorted(exons) != spans:
        raise ValueError(f"tRNA 内含子与 GFF3 外显子不符 {spans} {exons}")
    if strand == "-":
        return "".join(seq[end - b:end - a + 1] for a, b in reversed(spans))
    return "".join(seq[a - start:b - start + 1] for a, b in spans)


def build(genome_path, scan, out):
    out.mkdir()
    idx = fai(genome_path)
    stats = (scan / "scan.stats").read_text()
    size = int(re.search(r"Bases read:\s+(\d+)", stats).group(1))
    if size != sum(line[0] for line in idx.values()):
        raise ValueError("tRNAscan-SE 扫描总碱基数与基因组不一致")
    raw = {h.split()[0]: seq for h, seq in fasta(scan / "scan.fa")}
    folds = structures(scan / "scan.ss")
    exons = exon_table(scan / "scan.gff3")
    records, spliced, mature = [], {}, {}
    groups = Counter()
    with genome_path.open("rb") as genome:
        for line in (scan / "nuclear.out").read_text().splitlines()[3:]:
            fields = [x.strip() for x in line.split("\t")]
            chrom, number, a, b, aa, anticodon, i, j, score, hmm, ss, model, iso, note = fields
            name = f"{chrom}.trna{number}"
            start, end = sorted((int(a), int(b)))
            strand = "+" if int(a) < int(b) else "-"
            seq = fetch(genome, idx, chrom, start, end, strand)
            original, unpaired = folds.pop(name)
            if raw.pop(name) != seq or original != seq:
                raise ValueError(f"{name} 与基因组方向或序列不一致")
            label = "pseudo" if "pseudo" in note else note.split(",")[-1].strip()
            if label == "high confidence set":
                rna = splice(seq, start, end, strand, int(i), int(j), exons[name])
                if set(rna) - set("ACGT"):
                    label = "ambiguous bases"
                else:
                    spliced[name] = rna
                    mature[name] = with_cca(rna, unpaired)
            groups[label] += 1
            records.append((name, chrom, start, end, strand, aa, anticodon, i, j, score,
                            hmm, ss, model, iso, note, label, unpaired))
    if raw or folds:
        raise ValueError("预测序列、结构和分级的记录数不一致")
    ids = write_unique(out / "species_tRNA.fa", "tRNA", mature.values())
    native = write_unique(out / "spliced.fa", "spliced", spliced.values())
    rows = []
    for row in records:
        name = row[0]
        if name in mature:
            row += (native[spliced[name]], int(spliced[name] != mature[name]), ids[mature[name]])
        else:
            row += ("", "", "")
        rows.append(row)
    write_table(out / "loci.tsv", "locus chrom start end strand type anticodon intron_from intron_to "
                "score hmm ss model isotype_score note group unpaired_3p spliced_id cca_added sequence_id", rows)
    summary = [("predictions", len(records)), ("main_loci", len(mature)),
               ("spliced_unique", len(native)), ("mature_unique", len(ids)),
               ("with_intron", sum(int(r[7]) != 0 for r in records if r[0] in mature)),
               ("cca_added", sum(mature[k] != v for k, v in spliced.items())),
               ("body_ends_cca", sum(v.endswith("CCA") and mature[k] != v for k, v in spliced.items()))]
    write_table(out / "summary.tsv", "metric count", summary + sorted(groups.items()))
    print(dict(summary))


if __name__ == "__main__":
    build(Path("../03a/01_genome/genome.fa"), Path("trna_scan"), Path("tRNA"))
