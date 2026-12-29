"""从四行式 Clean FASTQ 独立复数 03b 重叠序列，输出仅作核对，不并入主计数。"""
from collections import Counter
from pathlib import Path
import csv
import gzip
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "03b"))
from common import table
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "01-02/scripts"))
from released_samples import released


def direct_counts(path, targets, expected):
    hits = Counter()
    opener = gzip.open if str(path).endswith(".gz") else open
    n = 0
    with opener(path, "rb") as data:
        for header in data:
            seq = data.readline().strip().upper().replace(b"U", b"T")
            plus, quality = data.readline(), data.readline().rstrip(b"\r\n")
            if not (header.startswith(b"@") and plus.startswith(b"+") and len(seq) == len(quality) > 0):
                raise ValueError(f"{path} 请核对第 {n+1} 条 FASTQ")
            if seq in targets:
                hits[seq] += 1
            n += 1
    if n != expected:
        raise ValueError(f"{path} 条数与放行清单不符")
    return hits


def run():
    folder = Path("../01-02")
    samples = released(folder)
    panel = {r["mature_id"]: r["sequence"] for r in table("../03b/check/shared.tsv")}
    targets = {seq.encode() for seq in panel.values()}
    out = Path("recount")
    out.mkdir()
    with (out / "shared.fa").open("x") as fa:
        for mid, seq in panel.items():
            fa.write(f">{mid}\n{seq}\n")
    columns = []
    for r in samples:
        hits = direct_counts(folder / r["clean_fastq"], targets, int(r["clean"]))
        columns.append(hits)
        print(r["sample"], len(hits), hits.total(), flush=True)
    with (out / "counts.tsv").open("x") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["mature_id", "sequence"] + [r["sample"] for r in samples])
        for mid, seq in panel.items():
            writer.writerow([mid, seq] + [data[seq.encode()] for data in columns])


if __name__ == "__main__":
    run()
