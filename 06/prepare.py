"""06a 准备 05c 的原始评分窗口、04 全库清单及 clean FASTQ 链接。"""
import re
from pathlib import Path
from shutil import copyfile

from tables import fasta, indexed, write


def prepare():
    if Path("06a").exists():
        raise FileExistsError("06a 已存在，请保留原目录，改用新工作目录")
    if not re.fullmatch(r"[/A-Za-z0-9_.-]+", str(Path.cwd())):
        raise ValueError("miRScore 0.3.7 需使用仅含英文、数字、点、下划线和连字符的路径")
    source = Path("../05/05c")
    windows = indexed(source/"id_map.tsv", "mirscore_id")
    hairpins = fasta(source/"hairpin.fa")
    arms = fasta(source/"mature.fa")
    if not windows or windows.keys() != hairpins.keys() or len(arms) != 2*len(windows):
        raise ValueError("05c 窗口与 FASTA 不符或无可评分记录")
    for key, w in windows.items():
        for side in ("5p", "3p"):
            seq = arms[key+"-"+side]
            start = int(w[side+"_pos"])-1
            if not seq or hairpins[key][start:start+len(seq)] != seq:
                raise ValueError((key, side, "窗口内坐标不符"))

    reads = Path("../04/inputs")
    samples = indexed(reads/"samples.tsv", "sample")
    used = indexed("../04/predictions/all/libraries.tsv", "sample")
    if not samples or samples.keys() != used.keys():
        raise ValueError("04 主分析文库不完整")
    libraries = []
    for i, (name, s) in enumerate(samples.items()):
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name) or s["clean"] != used[name]["clean"]:
            raise ValueError(("样本名或 reads 数异常", name))
        file = reads/"reads"/(name+"_trimmed.fq")
        if not file.is_file() or not file.stat().st_size or int(s["clean"]) < 1:
            raise ValueError(file)
        # 简短文件名避免 miRScore 从 FASTQ 文件名构建文库编号时产生歧义。
        libraries.append(dict(sample=name, group=s["group"], clean=s["clean"],
                              library=f"A{i:04d}_trimmed_s", file=f"A{i:04d}_trimmed.fq"))

    out = Path("06a/inputs")
    out.mkdir(parents=True)
    for file in ("id_map.tsv", "hairpin.fa", "mature.fa"):
        copyfile(source/file, out/file)
    for r in libraries:
        (out/r["file"]).symlink_to((reads/"reads"/(r["sample"]+"_trimmed.fq")).resolve(strict=True))
    write(out/"libraries.tsv", libraries)
    print("待评分窗口", len(windows), "文库", len(libraries),
          "clean reads", sum(int(r["clean"]) for r in libraries))


if __name__ == "__main__":
    prepare()
