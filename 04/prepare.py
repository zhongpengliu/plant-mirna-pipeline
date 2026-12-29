"""从 01–02 放行表准备 04 的共享输入，不筛选任何序列。"""
import csv
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "01-02/scripts"))
from released_samples import released


def discovery_samples(folder):
    rows = released(folder)
    for row in rows:
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", row["sample"]):
            raise ValueError(f"样本名仅支持字母、数字、连字符、下划线，首字符须为字母或数字。{row['sample']}")
    return sorted(rows, key=lambda row: row["sample"])


def prepare():
    clean = Path("../01-02")
    reference = Path("../03a/01_genome")
    out = Path("inputs")
    if re.search(r"[\s,]", str(Path.cwd())):
        raise ValueError("外部预测软件要求工作目录不含空白和逗号")
    rows = discovery_samples(clean)
    ext = "ebwtl" if (reference / "genome.1.ebwtl").is_file() else "ebwt"
    out.mkdir()
    reads = out / "reads"
    reads.mkdir()
    # 多个软件按 FASTA 文件名寻找 Bowtie 1 索引。只读复用 03a 的同一套索引。
    (out / "genome.fa").symlink_to((reference / "genome.fa").resolve(strict=True))
    shutil.copyfile(reference / "genome.fa.fai", out / "genome.fa.fai")
    for part in ["1", "2", "3", "4", "rev.1", "rev.2"]:
        index = reference / f"genome.{part}.{ext}"
        (out / f"genome.fa.{part}.{ext}").symlink_to(index.resolve(strict=True))
    for row in rows:
        fq = clean / row["clean_fastq"]
        target = reads / (row["sample"] + "_trimmed.fq")
        if fq.suffix == ".gz":
            with target.open("xb") as handle:
                subprocess.run(["pigz", "-p", "2", "-dc", fq], stdout=handle, check=True)
        else:
            target.symlink_to(fq.resolve(strict=True))
        lines = int(subprocess.check_output(["wc", "-l", target]).split()[0])
        if lines != 4 * int(row["clean"]):
            raise ValueError(f"FASTQ 行数与放行表不一致。{target}")
        print(row["sample"], row["clean"])
    # 全部解压和核验完成后才提供输入清单。一个文库只计一次。
    with (out / "samples.tsv").open("x") as handle:
        fields = ["sample", "group", "clean"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    print("Clean reads", sum(int(r["clean"]) for r in rows))


if __name__ == "__main__":
    prepare()
