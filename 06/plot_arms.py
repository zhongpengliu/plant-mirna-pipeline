"""按 miRScore 最终 CSV 同步画双臂。输入 06a 或 optional/order，输出原路径 RNAplots。"""
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import re
import subprocess

from tables import fasta, indexed
from processing import official_side


@dataclass(frozen=True)
class Plot:
    name: str
    seq: str
    result: str
    m_side: str
    m: tuple
    ms: tuple

    def file(self, kind):
        group = {"Pass": "passed", "Fail": "failed"}[self.result]
        suffix = {"RNAplots": "_plot.pdf", "strucVis": ".ps.pdf"}[kind]
        return Path(kind)/group/(self.name + suffix)


def expected(run):
    """应出图集合按完整输入和最终评分确定。只跳过官方明确未评分的无效结构。"""
    inputs = run/"inputs"
    ids = indexed(inputs/"id_map.tsv", "mirscore_id")
    prec = fasta(inputs/"hairpin.fa")
    arms = fasta(inputs/"mature.fa")
    scores = indexed(run/"mirscore/miRScore_results.csv", "name")
    if not ids or ids.keys() != prec.keys() or ids.keys() != scores.keys():
        raise ValueError("评分窗口与输入 ID 不完整或不一致")
    if arms.keys() != {k+"-"+s for k in ids for s in ("5p", "3p")}:
        raise ValueError("双臂 FASTA 与窗口清单不一致")
    for k, w in ids.items():
        r, seq = scores[k], prec[k]
        if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", k) or not re.fullmatch("[ACGT]+", seq):
            raise ValueError((k, "不支持的窗口名或前体"))
        if len(seq) != int(w["length"]) or len(seq) != int(r["precLen"]) or r["result"] not in ("Pass", "Fail"):
            raise ValueError((k, "前体长度或判定错误"))
        positions, duplex = {}, {}
        for side in ("5p", "3p"):
            arm = arms[k+"-"+side]
            start = int(w[side+"_pos"])
            stop = start + len(arm) - 1
            if not arm or start < 1 or seq[start-1:stop] != arm:
                raise ValueError((k, side, "双臂与前体不符"))
            positions[side] = start, stop
            duplex[side+"_seq"] = arm
        if positions["5p"][1] >= positions["3p"][0]:
            raise ValueError((k, "两臂相交或方向颠倒"))
        # 06b 同一套坐标校验。mSeq 可能在任意一臂，不能按输入先后指定。
        side = official_side(r, duplex, positions, seq)
        if r["flags"] == "Hairpin structure invalid":
            if r["result"] != "Fail" or any(r[f] != "NA" for f in ("mReads","msReads","totReads")):
                raise ValueError((k, "无效结构却有有效评分"))
            yield Plot(k, seq, "Fail", "", (), ())
            continue
        if not side or float(r["mReads"]) < float(r["msReads"]):
            raise ValueError((k, "缺少双臂位置或丰度顺序矛盾"))
        other = "3p" if side == "5p" else "5p"
        yield Plot(k, seq, r["result"], side, positions[side], positions[other])


def draw(item, target):
    """RNAfold 完成后再运行 RNAplot。图例、标记共用 CSV 的 1-based 闭区间。"""
    if target.exists() or target.is_symlink():
        raise FileExistsError(target)
    a, b = item.m
    c, d = item.ms
    pre = f"{a} {b} 8 1 0.5 0 omark {c} {d} 8 0 0.5 1 omark"
    other = "3p" if item.m_side == "5p" else "5p"
    # 图例在结构画布之外。橙色仅表示 mSeq，蓝色表示 msSeq，不代替 06c 的优势臂投票。
    legend = f"""gsave
/Helvetica-Bold findfont 14 scalefont setfont
0.11 0.19 0.25 setrgbcolor 40 752 moveto ({item.name}   /   {item.result}) show
/Helvetica findfont 12 scalefont setfont
1 0.5 0 setrgbcolor newpath 385 756 6 0 360 arc fill
0.11 0.19 0.25 setrgbcolor 398 752 moveto (mSeq  {item.m_side}  {a}-{b}) show
0 0.5 1 setrgbcolor newpath 570 756 6 0 360 arc fill
0.11 0.19 0.25 setrgbcolor 583 752 moveto (msSeq  {other}  {c}-{d}) show
grestore
46 22 translate
"""
    with TemporaryDirectory(dir=target.parent) as tmp:
        seq = ">plot\n" + item.seq.replace("T","U") + "\n"
        fold = subprocess.run(["RNAfold","--noPS"], input=seq, text=True, cwd=tmp,
                              stdout=subprocess.PIPE, check=True)
        subprocess.run(["RNAplot","--pre",pre], input=fold.stdout, cwd=tmp, text=True, check=True)
        eps = (Path(tmp)/"plot_ss.eps").read_text()
        marker = "%%EndComments\n"
        if eps.count(marker) != 1 or pre not in eps:
            raise ValueError((item.name, "RNAplot 输出或标记异常"))
        ps = eps.replace(marker, marker + legend)
        subprocess.run(["ps2pdf", "-dDEVICEWIDTHPOINTS=792", "-dDEVICEHEIGHTPOINTS=792",
                        "-dFIXEDMEDIA", "-", str(target)], input=ps, text=True, check=True)


def main(run):
    items = list(expected(run))
    root = run/"mirscore"
    if any((root/"RNAplots").rglob("*.pdf")):
        raise FileExistsError("RNAplots 已有 PDF，请使用新的工作目录")
    for item in items:
        if item.m_side:
            draw(item, root/item.file("RNAplots"))
    print("双臂图", sum(bool(x.m_side) for x in items), "总窗口", len(items))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    main(parser.parse_args().run)
