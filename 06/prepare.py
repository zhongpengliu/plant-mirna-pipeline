"""06a 准备 05c 的原始评分窗口、04 全库清单及 clean FASTQ 链接。"""
import re
from pathlib import Path
from shutil import copyfile, which

from tables import fasta, indexed, write


def scoring_copy(folder):
    """从 Pixi 生成只调整出图的工作副本。评分、覆盖深度和结构算法保持原样。"""
    # 0.3.7 无关闭 RNAplots 的选项。避免修改共享 Pixi 环境或让两套绘图器同时写文件。
    program = Path(which("miRScore")).read_text()
    begin = "    #Create RNAplots depicting MIRNA loci\n"
    end = "#Remove unecessary files and move to output directory\n"
    if ("version = '0.3.7'\n" not in program or
            program.count(begin) != 1 or program.count(end) != 1):
        raise ValueError("miRScore 版本或绘图段不受支持，请检查 06 的 Pixi 锁定环境")
    before, plots = program.split(begin)
    legacy, after = plots.split(end)
    if ('swap_mirnas("Results.csv")' not in before or "run_rnaplot(" not in legacy
            or "cleanup_directories()" not in after):
        raise ValueError("miRScore 绘图边界已变，停止准备")
    # strucVis 原生图注固定在结构内部。左栏只放图注，右侧等比放置原图。
    vis = Path(which("strucVis")).read_text()
    marker = r'print PSOUT "$legend_string\n";'
    layout = r'print PSOUT "gsave -48 0 translate\n$legend_string\ngrestore 185 108 translate 0.82 0.82 scale\n";'
    if ("my $version = '1.0.1';" not in vis or vis.count(marker) != 1 or
            before.count('cmd="strucVis -b ') != 2):
        raise ValueError("strucVis 版本或绘图命令不符")
    with (folder/"strucVis_layout.pl").open("x") as out:
        out.write(vis.replace(marker, layout))
    # miRScore 在输出目录 mirscore/ 内调用绘图程序。
    # 只修改写完最终结果后的 strucVis 出图条件。无效结构标记可与其他原因共存。
    guard = 'if mirna_dict[x][11]!="Hairpin structure invalid":'
    if before.count(guard)!=1 or before.index(guard)<before.index('swap_mirnas("Results.csv")'):
        raise ValueError("miRScore 覆盖图条件已变")
    before = before.replace(guard, 'if "Hairpin structure invalid" not in mirna_dict[x][11].split(";"):')
    before = before.replace('cmd="strucVis -b ', 'cmd="perl ../strucVis_layout.pl -b ')
    with (folder/"miRScore_scoring.py").open("x") as out:
        out.write(before + "    # RNAplots: see plot_arms.py after scoring.\n" + end + after)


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
    libraries, seen = [], set()
    for i, (name, s) in enumerate(samples.items()):
        if (not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name) or
                not s["group"].strip() or s["clean"] != used[name]["clean"]):
            raise ValueError(("样本名、分组或 reads 数异常", name))
        file = reads/"reads"/(name+"_trimmed.fq")
        if not file.is_file() or not file.stat().st_size or int(s["clean"]) < 1:
            raise ValueError(file)
        # 同一个 FASTQ 的别名或硬链接不能作为独立的生物学重复。
        stat = file.stat()
        identity = (stat.st_dev, stat.st_ino)
        if identity in seen:
            raise ValueError((name, "多个样本共用同一份 FASTQ"))
        seen.add(identity)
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
    scoring_copy(Path("06a"))
