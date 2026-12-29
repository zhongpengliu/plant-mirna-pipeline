"""逐样本读已放行 FASTQ，按完整序列计数。保留单次出现和多次出现的全部 reads。"""
from collections import defaultdict
from pathlib import Path
import sys
import tomllib

import dnaio

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "01-02/scripts"))
from released_samples import released


def build(folder, out):
    samples = released(folder)
    profile = tomllib.loads((folder / "library_profile.toml").read_text())
    lo, hi = profile["min_length"], profile["max_length"]
    out.mkdir()
    counts = defaultdict(lambda: [0] * len(samples))
    with (out / "samples.tsv").open("x") as report:
        print("sample", "clean", "distinct", "min_length", "max_length", sep="\t", file=report)
        for i, row in enumerate(samples):
            n = distinct = 0
            with dnaio.open(folder / row["clean_fastq"], mode="r", fileformat="fastq") as reads:
                for read in reads:
                    seq = read.sequence.upper().replace("U", "T")
                    values = counts[seq]
                    if values[i] == 0:
                        distinct += 1
                    values[i] += 1
                    n += 1
            if n == 0 or n != int(row["clean"]):
                raise ValueError(f'{row["sample"]} reads 数与 release.tsv 不符')
            print(row["sample"], n, distinct, lo, hi, sep="\t", file=report)
            print(row["sample"], n, distinct, flush=True)

    # 数字 ID 按序列排序，只作为本次计数表与全部比对位置的连接键。
    with (out / "counts.tsv").open("x") as matrix, (out / "reads.fa").open("x") as fa:
        print("id", "sequence", *(r["sample"] for r in samples), sep="\t", file=matrix)
        for key, seq in enumerate(sorted(counts), 1):
            if not lo <= len(seq) <= hi or set(seq) - set("ACGT"):
                raise ValueError(f"序列超出上游约定，停止并核对 {seq}")
            matrix.write(f"{key}\t{seq}\t" + "\t".join(map(str, counts[seq])) + "\n")
            fa.write(f">{key}\n{seq}\n")
    print(len(counts), "distinct sequences", flush=True)


if __name__ == "__main__":
    build(Path("../01-02"), Path("counts"))
