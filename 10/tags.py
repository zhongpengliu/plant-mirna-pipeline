"""10b 逐库保留 ≥16 nt 的 ACGT 片段。展开版给 PAREsnip2，带次数版给 Bowtie。"""
from collections import Counter
from pathlib import Path
import gzip
import sys
from pare_io import libraries, newdir, rows, table

name = sys.argv[1]
lib = libraries()[name]
source = Path("10a") / name
qc, = rows(source / "summary.tsv")
if any(qc[k] != lib[k] for k in ("library", "group", "umi", "structure", "adapter")):
    raise ValueError("10a 的文库登记与当前不一致")
out = newdir(Path("10b") / name)
count, lengths = Counter(), Counter()
total = kept = 0
with gzip.open(source / f"{name}.clean.fq.gz", "rt", encoding="ascii") as f, (out / f"{name}.fa").open("x") as g:
    for head in f:
        seq, sep, qual = f.readline().strip().upper(), f.readline(), f.readline().strip()
        if not head.startswith("@") or not sep.startswith("+") or not seq or len(qual) != len(seq):
            raise ValueError(f"FASTQ 格式异常，第 {total+1} 条")
        total += 1
        if len(seq) < 16 or seq.strip("ACGT"):
            continue
        kept += 1
        count[seq] += 1
        lengths[len(seq)] += 1
        g.write(f">r{kept}\n{seq}\n")
if total != int(qc["clean"]) or not kept:
    raise ValueError("清洗计数不符或标签为空")
with (out / "tags.fa").open("x") as f:
    for i, (seq, n) in enumerate(count.items(), 1):
        f.write(f">tag{i}_x{n}\n{seq}\n")
table(out / "lengths.tsv", [dict(library=name, nt=k, retained=n) for k,n in sorted(lengths.items())])
table(out / "summary.tsv", [dict(**qc, retained=kept, distinct=len(count), min_nt=min(lengths), max_nt=max(lengths))])
print(name, kept, len(count), min(lengths), max(lengths))
