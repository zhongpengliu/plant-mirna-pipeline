"""汇总四个 Rfam 模型，使用同链 Barrnap 区间交叉核对。所有命中都留表。"""
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path
import re

from common import write_table, write_unique
from sequence import fai, fetch

# Barrnap 把真核大亚基统称为 28S，植物参考用 LSU 表示 25S/26S。
TYPES = {"RF00001": "5S", "RF00002": "5.8S", "RF01960": "18S", "RF02543": "LSU"}
HMM_NAMES = {"5S_rRNA": "5S", "5_8S_rRNA": "5.8S", "18S_rRNA": "18S", "28S_rRNA": "LSU"}


def read_barrnap(path):
    groups = defaultdict(list)
    for line in path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        chrom, _, kind, a, b, _, strand, _, attrs = line.split("\t")
        if kind == "rRNA":
            name = HMM_NAMES[re.search(r"Name=([^;]+)", attrs).group(1)]
            groups[chrom, strand, name].append((int(a), int(b), "(partial)" in attrs))
    return {key: (sorted(rows), max(b - a + 1 for a, b, _ in rows))
            for key, rows in groups.items()}


def best_hmm(group, start, end):
    """返回两区间各自被覆盖比例的较小值。优先选择非片段的重叠记录。"""
    rows, longest = group
    first = bisect_left(rows, (start - longest + 1,))
    best = (False, 0, 0, 0)
    for i in range(first, len(rows)):
        a, b, partial = rows[i]
        if a > end:
            break
        overlap = min(b, end) - max(a, start) + 1
        if overlap > 0:
            fraction = overlap / max(end - start + 1, b - a + 1)
            best = max(best, (not partial, fraction, a, b))
    return best


def check_scan(scan, idx):
    stats = (scan / "search.txt").read_text()
    totals = re.findall(r"Target sequences:\s+(\d+)\s+\((\d+) residues searched", stats)
    expected = (str(len(idx)), str(2 * sum(row[0] for row in idx.values())))
    if totals != [expected] * len(TYPES):
        raise ValueError("四个模型未覆盖完整基因组双链，请查看 search.txt")
    lengths = {}
    for line in (scan / "rrna.cm").read_text().splitlines():
        if line.startswith("ACC "):
            accession = line.split()[1]
        elif line.startswith("CLEN "):
            lengths[accession] = int(line.split()[1])
    if lengths.keys() != TYPES.keys():
        raise ValueError("核对四个 rRNA 模型编号")
    return lengths


def evaluate(trunc, coverage, ratio, supported, overlap, seq):
    # 保守筛选近全长参考的工作值。仅用于建库，不决定 reads 的去留。
    notes = []
    if trunc != "no" or coverage < 0.90:
        notes.append("incomplete_model")
    if not 0.90 <= ratio <= 1.10:
        notes.append("length")
    if not supported or overlap < 0.80:
        notes.append("weak_hmm_overlap")
    if set(seq) - set("ACGT"):
        notes.append("ambiguous_bases")
    return ",".join(notes) or "supported"


def build(genome_path, scan, hmm_path, out):
    out.mkdir()
    idx = fai(genome_path)
    lengths = check_scan(scan, idx)
    hmm = read_barrnap(hmm_path)
    rows, accepted, summary = [], [], []
    with genome_path.open("rb") as genome:
        for line in (scan / "hits.tbl").read_text().splitlines():
            if not line or line.startswith("#"):
                continue
            f = line.split()
            chrom, acc, strand = f[0], f[3], f[9]
            role, size = TYPES[acc], lengths[acc]
            start, end = sorted(map(int, f[7:9]))
            seq = fetch(genome, idx, chrom, start, end, strand)
            coverage = (int(f[6]) - int(f[5]) + 1) / size
            group = hmm.get((chrom, strand, role), ([], 0))
            full, overlap, a, b = best_hmm(group, start, end)
            status = evaluate(f[10], coverage, len(seq) / size, full, overlap, seq)
            accepted.append(seq if status == "supported" else "")
            rows.append((role, acc, chrom, start, end, strand, len(seq), size, f[5], f[6],
                         f"{coverage:.4f}", f[14], f[15], f[10], a or "", b or "",
                         int(full), f"{overlap:.4f}", status))
    ids = write_unique(out / "species_rRNA.fa", "rRNA", filter(bool, accepted))
    write_table(out / "loci.tsv", "type accession chrom start end strand length model_length "
                "model_from model_to coverage bits evalue trunc hmm_start hmm_end hmm_full "
                "reciprocal_overlap status sequence_id",
                ((*r, ids.get(s, "")) for r, s in zip(rows, accepted, strict=True)))
    for role in TYPES.values():
        chosen = [s for r, s in zip(rows, accepted, strict=True) if r[0] == role]
        number_hmm = sum(len(records) for k, (records, _) in hmm.items() if k[2] == role)
        summary.append((role, len(chosen), number_hmm, sum(map(bool, chosen)),
                        len(set(chosen) - {""})))
    write_table(out / "summary.tsv", "type cm_hits hmm_hits main_loci unique_sequences", summary)
    print((out / "summary.tsv").read_text())
    if not all(row[3] for row in summary):
        print("请注意，至少一类没有双方法支持的近全长参考，详见 loci.tsv。")


if __name__ == "__main__":
    build(Path("../03a/01_genome/genome.fa"), Path("rrna_scan"),
          Path("rrna_hmm/euk.gff3"), Path("rRNA"))
