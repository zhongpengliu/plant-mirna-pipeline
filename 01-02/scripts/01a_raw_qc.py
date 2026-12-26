"""01a 只读全量 raw FASTQ。检查交付文件，运行 FastQC、SeqKit、MultiQC 并核对计数。"""
import hashlib
import subprocess
from collections import Counter
from batch import run_samples, qc_tools, multiqc
from itertools import batched
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from fastq_io import EXPECTED_LENGTH, RAW, read_samples, records, write_table, origin

OUT = Path("01a_raw_qc")


def check_fastq(path):
    lengths = Counter()
    sources = Counter()
    qhist = np.zeros(256, dtype=np.int64)
    n_bases = n_reads = gc = 0
    for chunk in batched(records(path), 16384):
        bases = b"".join(seq for _, seq, _ in chunk)
        quals = b"".join(q for _, _, q in chunk)
        if bases.translate(None, b"ACGTN"):
            raise ValueError(f"{path.name} 含 ACGTN 之外的碱基，请核对文库")
        if any(h.split(None, 1)[-1].startswith(b"2:") for h, _, _ in chunk):
            raise ValueError(f"{path.name} 出现 R2 标记，请核对是否为单端文库")
        lengths.update(len(seq) for _, seq, _ in chunk)
        sources.update(origin(h) for h, _, _ in chunk)
        n_bases += bases.count(b"N")
        n_reads += sum(b"N" in seq for _, seq, _ in chunk)
        gc += bases.count(b"G") + bases.count(b"C")
        qhist += np.bincount(np.frombuffer(quals, dtype=np.uint8), minlength=256)
    if not lengths or qhist[:33].any() or qhist[127:].any():
        raise ValueError(f"{path.name} 空文件或质量字符不符合 Phred+33 可打印范围")
    n, total = sum(lengths.values()), int(qhist.sum())
    print(path.name, n, "reads", dict(lengths))
    return dict(sources=sources, phred=qhist[33:127], reads=n, bases=total, min_len=min(lengths), max_len=max(lengths),
                Q20_bases=int(qhist[53:].sum()), Q30_bases=int(qhist[63:].sum()),
                Q20_pct=round(100*qhist[53:].sum()/total, 6),
                Q30_pct=round(100*qhist[63:].sum()/total, 6),
                GC_pct=round(100*gc/total, 6), N_bases=n_bases, N_reads=n_reads,
                N_base_pct=round(100*n_bases/total, 6), N_read_pct=round(100*n_reads/n, 6))


def fastqc_summary(sample):
    with ZipFile(OUT / "fastqc" / f"{sample}_fastqc.zip") as z:
        lines = z.read(f"{sample}_fastqc/fastqc_data.txt").decode().splitlines()
    flags = {}
    basic = {}
    duplicate = "NA"
    for line in lines:
        if line.startswith(">>") and line != ">>END_MODULE":
            module, status = line[2:].split("\t")
            flags[module] = status.upper()
        elif line.startswith(("Total Sequences\t", "Encoding\t", "Filename\t")):
            key, value = line.split("\t")
            basic[key] = value
        elif line.startswith("#Total Deduplicated Percentage\t"):
            duplicate = round(100 - float(line.split("\t")[1]), 4)
    return basic, flags, duplicate


def inspect(row):
    path = RAW / row["fastq"]
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f"文件为空或不存在 {path}")
    delivery = RAW / "md5.txt"
    if delivery.is_file():
        entries = [s.split(maxsplit=1) for s in delivery.read_text().splitlines() if s.strip()]
        matched = [x[0].lower() for x in entries if len(x)==2 and x[1].lstrip("*") in (path.name, "./"+path.name)]
        with path.open("rb") as f:
            if matched != [hashlib.file_digest(f, "md5").hexdigest()]:
                raise ValueError("交付 MD5 缺失、重复或不一致")
    subprocess.run(["gzip", "-t", path], check=True)
    qc = check_fastq(path)
    stat = qc_tools(path, OUT)
    basic, flags, duplicate = fastqc_summary(path.name.rsplit(".", 2)[0])
    for col, key in [("num_seqs", "reads"), ("sum_len", "bases"), ("min_len", "min_len"),
                     ("max_len", "max_len"), ("sum_n", "N_bases")]:
        if int(stat[col]) != qc[key]:
            raise ValueError(f"SeqKit 的 {col} 与逐条统计不一致")
    if basic.get("Filename") != path.name or int(basic.get("Total Sequences", -1)) != qc["reads"]:
        raise ValueError("FastQC 文件名或总数不匹配")
    if "Sanger" not in basic.get("Encoding",""):
        raise ValueError("质量编码不符合 Phred+33")
    review = [m for m in ("Per base sequence quality",
                          "Per base N content", "Per sequence quality scores") if flags.get(m) != "PASS"]
    if EXPECTED_LENGTH is not None and (qc["min_len"] != EXPECTED_LENGTH or qc["max_len"] != EXPECTED_LENGTH):
        review.append("unexpected_read_length")
    sources = qc.pop("sources")
    phred = qc.pop("phred")
    result = dict(**row, **qc, duplicate_est_pct=duplicate, md5="PASS" if delivery.is_file() else "NA",
                  gzip="PASS", format="PASS", counts="PASS",
                  review="WARN" if review else "PASS", reason="|".join(review) or "-")
    return result, stat, flags, sources, phred


def main():
    rows = read_samples()
    OUT.mkdir()
    (OUT / "fastqc").mkdir()
    summaries, stats, modules, sources, scores = [], [], [], [], []
    for qc, stat, flags, origins, phred in run_samples(inspect, rows, OUT):
        name = qc["sample"]
        summaries.append(qc)
        stats.append(stat)
        for q, count in enumerate(phred):
            if count:
                scores.append(dict(sample=name, phred=q, bases=int(count),
                                   pct=round(100*int(count)/qc["bases"], 8)))
        for (instrument, run, flowcell, lane), count in sorted(origins.items()):
            sources.append(dict(sample=name, instrument=instrument, run=run, flowcell=flowcell,
                                lane=lane, reads=count, sample_pct=round(100*count/qc["reads"], 6)))
        modules.extend(dict(sample=name, module=m, status=s) for m, s in flags.items())
    multiqc(OUT, stats)
    write_table(OUT / "technical_sources.tsv", sources)
    write_table(OUT / "phred.tsv", scores)
    write_table(OUT / "fastqc_modules.tsv", modules)
    write_table(OUT / "raw_qc_summary.tsv", summaries)
    print(f"01a 完成 {len(summaries)}/{len(rows)}，隔离 {len(rows)-len(summaries)} 个样本。")


if __name__ == "__main__":
    main()
