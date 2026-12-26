"""可选交付核验。仅核对 A/B/C 文件中的记录标识符及数量，不重算接头结论。"""
import csv
from concurrent.futures import ProcessPoolExecutor
from itertools import islice
from pathlib import Path

from isal import igzip


def check(sample):
    seen = set()
    totals, overlap = [], []
    for part in "ABC":
        path = Path("01b_prediction") / sample / f"{part}.fq.gz"
        with igzip.open(path, "rb") as file:
            names = [line.split()[0] for line in islice(file, 0, None, 4)]
        totals.append(len(names))
        overlap.append(sum(h in seen for h in names))
        seen.update(names)
    return sample, *totals, sum(overlap), sum(totals)-len(seen)


if __name__ == "__main__":
    with Path("01b_prediction/predictions.tsv").open() as f:
        samples = [row["sample"] for row in csv.DictReader(f, delimiter="\t")]
    print("sample\tA\tB\tC\tshared_with_earlier_set\trepeated_ids")
    with ProcessPoolExecutor(4) as pool:
        for record in pool.map(check, samples):
            print(*record, sep="\t")
