#!/usr/bin/env python3
"""只核对 P2 原前体与双臂；不准备评分窗口，不补侧翼。

输入：01_arms.tsv、基因组 FASTA/.fai（samtools 必须在 PATH）。
输出：02_precursors.tsv、02_conflicts.tsv；序列/坐标原样保留。
即使原前体短于 50 nt 或两臂贴边，也不因此拒绝；评分准备统一由模块 05 完成。
不拼接不同预测、不搜索附近坐标、不重折叠或宣布通过 miRNA 验证。
"""
import argparse
import subprocess
from pathlib import Path
from common import HERE, read_tsv, unused, write_tsv

EXTRA = ("verify_status", "verify_reason")


class Genome:
    def __init__(self, path):
        # .fai belongs to the project alias, never to the external genome source.
        self.path = path.absolute()
        with Path(str(self.path) + ".fai").open() as handle:
            self.lengths = {f[0]: int(f[1]) for f in (line.split("\t") for line in handle)}

    def fetch(self, chrom, strand, start, end):
        if not 1 <= start <= end <= self.lengths.get(chrom, 0):
            raise ValueError("基因组区间越界或染色体不存在")
        result = subprocess.run(["samtools", "faidx", str(self.path), f"{chrom}:{start}-{end}"],
                                capture_output=True, text=True, check=True)
        if not result.stdout.startswith(">"):
            raise ValueError("samtools 未返回 FASTA")
        seq = "".join(result.stdout.splitlines()[1:]).upper()
        if len(seq) != end - start + 1 or set(seq) - set("ACGT"):
            raise ValueError("基因组提取长度不符或含非 A/C/G/T 碱基")
        return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1] if strand == "-" else seq


def verify(row, genome):
    """按已有坐标精确核对，不延长、不搜索、不改变原预测。"""
    if row["export_status"] != "MATCHED":
        raise ValueError("01 双臂匹配待查，不进入坐标核验")
    chrom, strand = row["chrom"], row["strand"]
    start, end = int(row["source_start"]), int(row["source_end"])
    original = genome.fetch(chrom, strand, start, end)
    if original != row["original_precursor_seq"]:
        raise ValueError("原前体与换算后的基因组坐标不一致")
    for prefix, seq_field in (("mature", "mature_seq"), ("other", "other_seq")):
        a, b = int(row[prefix + "_start"]), int(row[prefix + "_end"])
        if not start <= a <= b <= end or genome.fetch(chrom, strand, a, b) != row[seq_field]:
            raise ValueError(f"{prefix} 候选臂坐标/序列与基因组不符")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    root = HERE.parents[3]
    parser.add_argument("--genome", type=Path,
                        default=root / "modules/03_reference/results/genome.fa")
    args = parser.parse_args()
    out = HERE / "results"
    paths = [out / name for name in ("02_precursors.tsv", "02_conflicts.tsv")]
    unused(paths)
    rows = read_tsv(out / "01_arms.tsv")
    if not rows:
        parser.error("01 没有任何候选调用")
    columns = tuple(rows[0]) + EXTRA
    genome = Genome(args.genome)
    for row in rows:
        row.update(dict.fromkeys(EXTRA, ""))
        try:
            verify(row, genome)
            row["verify_status"] = "VERIFIED"
        except (ValueError, subprocess.CalledProcessError) as error:
            row.update(verify_status="REVIEW", verify_reason=str(error))
    conflicts = [r for r in rows if r["verify_status"] != "VERIFIED"]
    write_tsv(paths[0], columns, rows)
    write_tsv(paths[1], columns, conflicts)
    print(f"02 原前体核验：VERIFIED={len(rows)-len(conflicts)}；待查={len(conflicts)}")
    print(f"输出：{out}；原前体未延伸，侧翼统一由 05_consensus 准备。")


if __name__ == "__main__":
    main()
