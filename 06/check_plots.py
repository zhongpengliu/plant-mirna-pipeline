"""按评分输入核验结构图和覆盖图。只读已生成文件，--report 指定时新建逐图核查表。"""
import argparse
import re
import subprocess
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

from plot_arms import expected
from tables import write


def decode(pdf, device, *options):
    command = ["gs", "-q", "-dSAFER", "-dBATCH", "-dNOPAUSE", "-dPDFSTOPONERROR",
               "-sDEVICE="+device, *options, "-sOutputFile=-", str(pdf.resolve())]
    p = subprocess.run(command, capture_output=True)
    if p.returncode or p.stderr:
        raise ValueError("PDF 解码错误 " + p.stderr.decode(errors="replace")[:150])
    return p.stdout


def labels(item, kind, text):
    """按官方结果独立核对图例中的臂、范围和顺序。坐标为 1-based 闭区间。"""
    if kind == "strucVis":
        label = f"Location: {item.name}:1-{len(item.seq)} plusName: {item.name}"
        if not re.search(re.escape(label.replace(" ","")) + r"5[’′']$", "".join(text.split())):
            raise ValueError("覆盖图的名称、位置、方向或 5' 标记不符")
    else:
        a, b = item.m
        c, d = item.ms
        first, second = ("5p","3p") if a < c else ("3p","5p")
        legend = f"{item.name} / {item.result} mSeq {first} {a}-{b} msSeq {second} {c}-{d}"
        if "".join(text.split()) != legend.replace(" ",""):
            raise ValueError("双臂图的窗口、判定、臂名或坐标不符")


def colours(item, bases, pixels, width):
    """从渲染图读图例色和每条臂的实际标记。防止文字正确、着色颠倒。"""
    def pixel(x,y):
        i = (y*width+x)*3
        return pixels[i:i+3]

    # 在该版固定画布的两个图例色点中心取样。
    scale = width // 792
    orange, blue = pixel(385*scale,36*scale), pixel(570*scale,36*scale)
    if orange not in (b"\xff\x80\x00", b"\xff\x7f\x00") or blue not in (b"\x00\x80\xff", b"\x00\x7f\xff"):
        raise ValueError("双臂图例颜色不符")
    for (a,b), right, wrong in ((item.m,orange,blue),(item.ms,blue,orange)):
        counts = Counter()
        for char in bases[a-1:b]:
            x, y, end, _ = map(int, char.attrib["bbox"].split())
            # txtwrite 给出字母的基线与左右边界。在字宽范围内取样，随绘图比例变化。
            for row in range(y-(end-x), y+1):
                for col in range(x,end+1):
                    counts[pixel(col,row)] += 1
        if counts[right] <= counts[wrong]:
            raise ValueError(f"图中 {a}-{b} 臂着色缺失或颠倒")


def check_pdf(path, item, kind):
    if not path.is_file() or path.is_symlink():
        raise ValueError("缺少独立 PDF")
    content = path.read_bytes()
    if not content.startswith(b"%PDF-") or not content.rstrip().endswith(b"%%EOF"):
        raise ValueError("PDF 空文件或不完整")
    # 长前体相邻两臂在 72 dpi 下可能相距不足一个像素。颜色和文字坐标同步放大。
    scale = 2 if kind=="RNAplots" else 1
    width = 792*scale
    dpi = f"-r{72*scale}"
    image = decode(path, "ppmraw", dpi)
    header = re.match(rb"P6\s+(?:#[^\n]*\n)*(\d+)\s+(\d+)\s+255\r?\n", image)
    if (not header or tuple(map(int,header.groups()))!=(width,width)
            or len(image)-header.end() != width*width*3):
        raise ValueError("页数或画布尺寸不符")
    pixels = image[header.end():]
    if not pixels.strip(b"\xff"):
        raise ValueError("空白页")
    # 原始绘制顺序保留弯曲的前体序列。逐碱基检查，不能只检查标题或文件大小。
    page = ET.fromstring(decode(path,"txtwrite","-dTextFormat=0",dpi))
    chars = list(page.iter("char"))
    bases = chars[-len(item.seq):]
    if "".join(c.get("c","") for c in bases).replace("U","T") != item.seq:
        raise ValueError("缺失、截断或前体不符")
    for char in bases:
        x, y, end, _ = map(int, char.attrib["bbox"].split())
        if x < 0 or end >= width or y >= width or y < end-x:
            raise ValueError("前体碱基越出画布")
        if kind == "strucVis" and x < 185:
            raise ValueError("覆盖图前体进入左侧图注区域")
    caption = chars[:-len(bases)]
    labels(item,kind,"".join(c.get("c","") for c in caption))
    # 末尾的 5′ 是结构本身的方向标记，前面的图注必须完整留在左栏。
    if kind == "strucVis":
        for char in caption[:-2]:
            x, _, end, _ = map(int, char.attrib["bbox"].split())
            if x < 0 or end >= 185:
                raise ValueError("覆盖图图注越出左栏")
    if kind == "RNAplots":
        colours(item,bases,pixels,width)


def check(run, report=None):
    root = run/"mirscore"
    wanted, rows = set(), []
    kinds = ("RNAplots","strucVis")
    for item in expected(run):
        for kind in kinds:
            rel = item.file(kind)
            status, reason = "NOT_DRAWN", "Hairpin structure invalid"
            if item.m_side:
                wanted.add(rel)
                try:
                    check_pdf(root/rel,item,kind)
                    status, reason = "PASS", ""
                except (OSError, ValueError, ET.ParseError) as e:
                    status, reason = "FAIL", " ".join(str(e).split())
            rows.append(dict(mirscore_id=item.name, kind=kind, score=item.result, nt=len(item.seq),
                             mSeq_arm=item.m_side, status=status, reason=reason,
                             file=str(rel) if item.m_side else ""))
    found = {p.relative_to(root) for kind in kinds for p in (root/kind).rglob("*.pdf")}
    for rel in sorted(found-wanted):
        rows.append(dict(mirscore_id="", kind=rel.parts[0], score="", nt="", mSeq_arm="",
                         status="FAIL", reason="未登记、错分组或不应绘制的 PDF", file=str(rel)))
    if report:
        write(report,rows)
    counts = Counter(r["status"] for r in rows)
    print(run, "应出图", len(wanted), "实际", len(found), "核查", dict(counts))
    if counts["FAIL"]:
        for row in rows:
            if row["status"] == "FAIL":
                print(row["file"], row["reason"])
        raise ValueError(f"{run} 图件核查失败，保留原件并停止")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", type=Path)
    p.add_argument("--report", type=Path)
    args = p.parse_args()
    check(args.run,args.report)
