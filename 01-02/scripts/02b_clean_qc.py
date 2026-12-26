"""02b 对最终 FASTQ 运行 FastQC、SeqKit 和 MultiQC，核对完整性及计数。"""
from batch import multiqc, qc_tools, run_samples
from zipfile import ZipFile

from project import OUT, CLEAN, QC, MIN_LEN, MAX_LEN
from fastq_io import write_table
from sampling import table


def verify(row, path, stats):
    name = row["sample"]
    stem = f"{name}.clean_fastqc"
    with ZipFile(QC / "fastqc" / f"{stem}.zip") as z:
        lines = z.read(f"{stem}/fastqc_data.txt").decode().splitlines()
    values = {}
    flags = {}
    for line in lines:
        if line.startswith(">>") and line != ">>END_MODULE":
            key, status = line[2:].split("\t")
            flags[key] = status.upper()
        elif line.startswith(("Total Sequences\t", "Filename\t", "Encoding\t", "#Total Deduplicated Percentage\t")):
            key, value = line.split("\t")
            values[key] = value
    if (values["Filename"] != path.name or
            not int(values["Total Sequences"]) == int(row["clean"]) == int(stats["num_seqs"])):
        raise ValueError(f"{name} FastQC、SeqKit、Cutadapt 计数或文件名不一致")
    if int(stats["sum_n"]) or not MIN_LEN <= int(stats["min_len"]) <= int(stats["max_len"]) <= MAX_LEN:
        raise ValueError(f"{name} 含 N 或长度越界")
    qc = dict(sample=name, reads=stats["num_seqs"], bases=stats["sum_len"],
              min_len=stats["min_len"], max_len=stats["max_len"], N_bases=stats["sum_n"],
              per_base_q=flags.get("Per base sequence quality", "NA"),
              adapter_content=flags.get("Adapter Content", "NA"),
              duplication=flags.get("Sequence Duplication Levels", "NA"),
              checks="PASS", fastqc_encoding=values.get("Encoding","NA"))
    modules = [dict(sample=name, module=m, status=s) for m, s in flags.items()]
    return qc, modules


def check_one(row):
    path = CLEAN / f"{row['sample']}.clean.fq.gz"
    stats = qc_tools(path, QC)
    qc, flags = verify(row, path, stats)
    return qc, flags, stats


if __name__ == "__main__":
    rows = table(OUT / "cleaning.tsv")
    QC.mkdir()
    (QC / "fastqc").mkdir()
    summaries, modules, stats = [], [], []
    for stat, flags, seqkit in run_samples(check_one, rows, QC, threads=True):
        summaries.append(stat)
        modules.extend(flags)
        stats.append(seqkit)
    multiqc(QC, stats)
    write_table(QC / "fastqc_modules.tsv", modules)
    write_table(QC / "qc_summary.tsv", summaries)
    print(f"02b 完成 {len(summaries)}/{len(rows)}，查看 qc_summary.tsv。")
