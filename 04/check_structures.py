"""核对 ShortStack 4.1 的每个 Y 簇与 strucVis 文本、单页 PDF。只检查，不修图或改候选。"""
import argparse
import csv
import re
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

from readers import dna, fasta, shortstack

# 复用 04 已锁定的 Ghostscript，避免集群登录节点与计算节点使用不同的 PDF 解析器。
GS = Path(__file__).resolve().parent / ".pixi/envs/mirna-shortstack/bin/gs"


def expected_plots(run):
    """分母来自预测表，逐条和 GFF、FASTA 对齐，不能从已存在的图反推。"""
    loci = {}
    with (run / "Results.txt").open() as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        fields = {"Name", "MIRNA", "Chrom", "Start", "End", "Strand"}
        if not fields <= set(rows.fieldnames or []):
            raise ValueError("Results.txt 缺少位点字段")
        for r in rows:
            if not r["MIRNA"] or None in r:
                raise ValueError("Results.txt 缺少 MIRNA 判定")
            if r["MIRNA"] == "Y":
                name = r["Name"]
                if not name or "/" in name or name in loci or r["Strand"] not in ("+", "-"):
                    raise ValueError(f"无效或重复的 Y 簇 {name}")
                loci[name] = (r["Chrom"], r["Start"], r["End"], r["Strand"])

    hairpins = {}
    with (run / "Results.gff3").open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9:
                raise ValueError("Results.gff3 应有九列")
            if f[2] == "MIRNA_hairpin":
                attrs = dict(x.split("=", 1) for x in f[8].split(";") if x)
                name = attrs.get("ID")
                if not name or name in hairpins:
                    raise ValueError(f"发夹 ID 缺失或重复 {name}")
                hairpins[name] = (f[0], f[3], f[4], f[6])
    if loci != hairpins:
        raise ValueError("Results.txt 的 Y 簇与 GFF3 发夹编号、范围或方向不一致")

    seqs = fasta(run / "mir.fasta") if loci else {}
    expected = {}
    for call in shortstack(run):  # 复用原生编号、前体和双臂完整性检查
        chrom, start, end, strand = loci[call.name]
        coord = f"{chrom}:{start}-{end}"
        key = f"{call.name}::{coord}({strand})"
        if key not in seqs:
            raise ValueError(f"mir.fasta 未匹配发夹 {key}")
        for arm in call.arms():
            offset = arm.start - int(start) if strand == "+" else int(end) - arm.end
            if offset < 0 or seqs[key][offset:offset + len(arm.seq)] != arm.seq:
                raise ValueError(f"mir.fasta 臂坐标或碱基与前体不符 {key}")
        direction = "plus" if strand == "+" else "minus"
        expected[call.name] = (f"{coord} {direction}", seqs[key])
    return expected


def ghostscript(pdf, device, *options):
    cmd = [GS, "-q", "-dSAFER", "-dBATCH", "-dNOPAUSE", "-dPDFSTOPONERROR",
           "-sDEVICE=" + device, *options, "-sOutputFile=-", pdf.resolve()]
    proc = subprocess.run(cmd, capture_output=True)
    if proc.returncode or proc.stderr:
        raise ValueError(f"PDF 解码失败 {device} " + proc.stderr.decode(errors="replace")[:180])
    return proc.stdout


def check_pdf(pdf, name, location, seq):
    # 实际渲染，空白页和损坏的图件不合格。XML 必须恰好为一页。
    data = pdf.read_bytes()
    if not data.startswith(b"%PDF-") or not data.rstrip().endswith(b"%%EOF"):
        raise ValueError("PDF 文件头或结尾不完整")
    image = ghostscript(pdf, "pgmraw", "-r72")
    header = re.match(rb"P5\s+(?:#[^\n]*\n)*(\d+)\s+(\d+)\s+255\r?\n", image)
    if not header or len(image) - header.end() != int(header[1]) * int(header[2]):
        raise ValueError("PDF 无法渲染为单页")
    if not image[header.end():].strip(b"\xff"):
        raise ValueError("PDF 空白页")
    page = ET.fromstring(ghostscript(pdf, "txtwrite", "-dTextFormat=0"))
    text = "".join(c.get("c", "") for c in page.iter("char"))
    # txtwrite 的原始绘制顺序保留 5′ 标记后的碱基。仅检查图例不能识别串图。
    hit = re.search(r"Location:\s*(.*?)Name:\s*(.*?)5[’′'](.*)$", text, re.S)
    if not hit or hit[1].strip() != location or hit[2].strip() != name:
        raise ValueError("PDF 的坐标、链向、簇名或 5′ 标记不符")
    bases = dna("".join(hit[3].split()))
    if not bases:
        raise ValueError("PDF 无结构碱基")
    if bases != seq:
        raise ValueError("PDF 碱基与前体不符")


def check_plot(folder, name, location, seq):
    txt, pdf = folder / (name + ".txt"), folder / (name + ".ps.pdf")
    for file in (txt, pdf):
        if not file.is_file() or not file.stat().st_size:
            raise ValueError("缺失或空文件 " + file.name)
    lines = txt.read_text().splitlines()
    if (len(lines) < 7 or lines[2] != "Location: " + location or
            lines[4] != "Locus Name: " + name or dna(lines[5]) != seq):
        raise ValueError("结构文本的坐标、链向、簇名或碱基不符")
    fold = lines[6].partition(" ")[0]
    if len(fold) != len(seq) or not re.fullmatch(r"[.()]+", fold):
        raise ValueError("结构文本的折叠串不完整")
    depth = 0
    for char in fold:
        depth += (char == "(") - (char == ")")
        if depth < 0:
            raise ValueError("结构文本的括号顺序错误")
    if depth:
        raise ValueError("结构文本的括号不成对")
    check_pdf(pdf, name, location, seq)


def check_structures(run, report=None):
    folder = run / "strucVis"
    expected = expected_plots(run)
    if not folder.is_dir() and (folder.exists() or folder.is_symlink()):
        raise ValueError(f"结构图目录不可用。{folder}")
    found = {p.name for p in folder.glob("*.pdf")} | {p.name for p in folder.glob("*.txt")}
    wanted = {name + suffix for name in expected for suffix in (".txt", ".ps.pdf")}
    rows = []
    for name, (location, seq) in expected.items():
        try:
            check_plot(folder, name, location, seq)
            rows.append([name, location, len(seq), "PASS", ""])
        except (OSError, ValueError, ET.ParseError) as exc:
            rows.append([name, location, len(seq), "FAIL", " ".join(str(exc).split())])
    for extra in sorted(found - wanted):
        rows.append([extra, "", "", "FAIL", "未登记的图件或文本"])
    if report:
        with report.open("x", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["locus", "location", "nt", "status", "reason"])
            writer.writerows(rows)
    failures = [row for row in rows if row[3] == "FAIL"]
    print(f"MIRNA=Y {len(expected)} 通过 {len(rows)-len(failures)} 异常记录 {len(failures)}")
    if failures:
        for row in failures:
            print(row[0], row[-1])
        raise ValueError(f"ShortStack 结构图核验失败，保留原件并停止。{run}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="本组合的 ShortStack run 目录")
    parser.add_argument("--report", type=Path, help="新建核查表，省略时只读")
    args = parser.parse_args()
    check_structures(args.run, args.report)
