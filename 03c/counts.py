"""逐样本读已放行 FASTQ，按完整序列计数。保留单次出现和多次出现的全部 reads。"""
from collections import defaultdict
from pathlib import Path
import csv
import tomllib

import dnaio


def released(folder):
    with (folder / "release.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    names = [r["sample"] for r in rows]
    if len(names) != len(set(names)) or any(not x for x in names):
        raise ValueError("样本名为空或重复")
    passed = [r for r in rows if r["status"] == "PASS"]
    if not passed or any(r["status"] not in {"PASS", "FAIL"} for r in rows):
        raise ValueError("请检查 release.tsv 的放行状态")
    paths = [(folder / r["clean_fastq"]).resolve(strict=True) for r in passed]
    if len(set(paths)) != len(paths):
        raise ValueError("多个样本指向同一个 Clean FASTQ")
    return passed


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
