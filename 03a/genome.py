"""01 读取 reference.toml。核对组装、TE 坐标与 Bowtie 1 索引。"""
import hashlib
from pathlib import Path
import subprocess
import tomllib
from typing import NamedTuple


class Contig(NamedTuple):
    length: int
    exact: str
    bowtie: str


def sequences(stream):
    """逐条比较碱基。原序列区分 IUPAC，Bowtie 的参考还原会把简并位点写成 N。"""
    records = {}
    codes = b"RYSWKMBDHV"
    mask = bytes.maketrans(codes, b"N" * len(codes))
    name = None
    for line in stream:
        if line.startswith(b">"):
            if name is not None:
                records[name] = Contig(size, exact.hexdigest(), masked.hexdigest())
            name = line[1:].split()[0].decode()
            if name in records:
                raise ValueError(f"重复序列名 {name}")
            size, exact, masked = 0, hashlib.sha256(), hashlib.sha256()
        else:
            seq = line.rstrip(b"\r\n").upper()
            if name is None or seq.translate(None, b"ACGTN" + codes):
                raise ValueError(f"FASTA 格式错误或非 DNA 字符 {name}")
            size += len(seq)
            exact.update(seq)
            masked.update(seq.translate(mask))
    if name is not None:
        records[name] = Contig(size, exact.hexdigest(), masked.hexdigest())
    if not records or any(r.length == 0 for r in records.values()):
        raise ValueError("空 FASTA 或空序列")
    return records


def check_te(lines, lengths):
    count = 0
    for number, line in enumerate(lines, 1):
        if line.startswith("##FASTA"):
            raise ValueError("TE 区间文件不应附带 FASTA")
        if line.startswith("#") or not line.strip():
            continue
        row = line.rstrip("\n").split("\t")
        if len(row) != 9 or not (1 <= int(row[3]) <= int(row[4]) <= lengths.get(row[0], 0)):
            raise ValueError(f"TE 第 {number} 行列数、序列名或坐标不符")
        count += 1
    if not count:
        raise ValueError("TE 文件没有可用区间")
    return count


def repeat_reference(config, out, lengths):
    """为 03c、05 和 07 共用同一份区间。07d 从可选的重复库读取家族名。"""
    if "te" not in config:
        if "repeat_families" in config:
            raise ValueError("repeat_families 需要配套的 te 区间文件")
        return "NA"
    te = out / "TE.gff"
    te.symlink_to(Path(config["te"]).resolve(strict=True))
    with te.open() as lines:
        count = check_te(lines, lengths)
    if "repeat_families" in config:
        library = Path(config["repeat_families"]).resolve(strict=True)
        with library.open() as f:
            if not next((s for s in f if s.strip()), "").startswith(">"):
                raise ValueError("repeat_families 应为未压缩的 FASTA")
        (out / "repeat_families.fa").symlink_to(library)
    return count


def te_path(folder):
    """03c 和 05b 根据 03a 验收记录区分未提供 TE 和已登记文件丢失。"""
    with (folder / "summary.tsv").open() as summary:
        counts = [line.rstrip().split("\t")[1] for line in summary if line.startswith("te_intervals\t")]
    if len(counts) != 1:
        raise ValueError("03a 的 TE 验收记录缺失或重复")
    path = folder / "TE.gff"
    if counts[0] == "NA":
        if path.exists() or path.is_symlink():
            raise ValueError("03a 未登记 TE 区间，却存在 TE.gff")
        return None
    if int(counts[0]) < 1 or not path.is_file() or not path.stat().st_size:
        raise ValueError("03a 已登记的 TE.gff 缺失或为空")
    return path


def bowtie_index(config, out, chrom):
    """给出旧索引前缀时只读复用。未提供时在本次输出目录新建。"""
    prefix = out / "genome"
    if "bowtie_index" in config:
        source = config["bowtie_index"]
        parts = ("1", "2", "3", "4", "rev.1", "rev.2")
        types = [t for t in ("ebwt", "ebwtl")
                 if all(Path(f"{source}.{p}.{t}").is_file() and
                        Path(f"{source}.{p}.{t}").stat().st_size for p in parts)]
        if len(types) != 1:
            raise ValueError(f"Bowtie 索引缺件或前缀不唯一 {source}")
        for part in parts:
            ext = f".{part}.{types[0]}"
            Path(str(prefix) + ext).symlink_to(Path(source + ext).resolve(strict=True))
    else:
        subprocess.run(["bowtie-build", "--threads", "4", out / "genome.fa", prefix], check=True)

    report = subprocess.check_output(["bowtie-inspect", "-s", prefix], text=True)
    (out / "bowtie_summary.txt").write_text(report)
    rows = [line.split("\t") for line in report.splitlines() if line.startswith("Sequence-")]
    if [(r[1].split()[0], int(r[2])) for r in rows] != [(n, r.length) for n, r in chrom.items()]:
        raise ValueError("Bowtie 索引的序列名、顺序或长度不一致")
    print("检查 Bowtie 参考碱基", flush=True)
    with subprocess.Popen(["bowtie-inspect", "-a", "65536", prefix], stdout=subprocess.PIPE) as proc:
        indexed = sequences(proc.stdout)
        if proc.wait() or {n: r.exact for n, r in indexed.items()} != {n: r.bowtie for n, r in chrom.items()}:
            raise ValueError("Bowtie 还原碱基与参考不符")


def main():
    config = tomllib.loads(Path("reference.toml").read_text())
    out = Path("01_genome")
    if out.exists():
        raise SystemExit(f"{out} 已存在，停止以免覆盖")
    out.mkdir()
    fasta = out / "genome.fa"
    fasta.symlink_to(Path(config["genome"]).resolve(strict=True))
    with fasta.open("rb") as src:
        chrom = sequences(src)
    lengths = {name: rec.length for name, rec in chrom.items()}
    for other in config.get("compare_genomes", []):
        print("比较基因组", other, flush=True)
        with open(other, "rb") as src:
            if sequences(src) != chrom:
                raise ValueError(f"{other} 与主组装的序列名或碱基不一致")
    # 在独立目录为这份物理文件建立 .fai，换行宽度不同的 FASTA 不共用索引。
    subprocess.run(["samtools", "faidx", fasta], check=True)
    fai = Path(str(fasta) + ".fai")
    indexed = [(line.split("\t")[0], int(line.split("\t")[1])) for line in fai.read_text().splitlines()]
    if indexed != list(lengths.items()):
        raise ValueError("FASTA 索引不匹配")
    te_count = repeat_reference(config, out, lengths)
    bowtie_index(config, out, chrom)
    longest = max(lengths.values())
    summary = {"contigs": len(lengths), "bases": sum(lengths.values()), "longest": longest,
               "bam_index": "CSI" if longest >= 2**29 else "BAI_or_CSI",
               "other_assemblies_matched": len(config.get("compare_genomes", [])),
               "te_intervals": te_count, "bowtie": "reused" if "bowtie_index" in config else "built"}
    print(summary)
    (out / "summary.tsv").write_text("metric\tvalue\n" + "".join(f"{k}\t{v}\n" for k, v in summary.items()))


if __name__ == "__main__":
    main()
