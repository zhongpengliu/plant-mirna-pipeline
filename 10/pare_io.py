"""文库和表格输入。每行是一份文库，绝不跨文库合并丰度。"""
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "09"))
from tables import rows, indexed, save, joined, fasta
from anchors import bond, genomic


def libraries():
    libs = indexed(rows("libraries.tsv"), "library")
    paths = set()
    for name, x in libs.items():
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name) or not x["group"].strip() or not x["fastq"].strip():
            raise ValueError(f"文库名或分组有误 {name}")
        if x["structure"] not in ("CONFIRMED", "UNCONFIRMED") or x["umi"] not in ("NONE", "UNKNOWN"):
            raise ValueError(f"{name} 请先按实际建库方案处理 UMI 或技术前缀")
        if x["adapter"] != "REMOVED" and not re.fullmatch("[ACGT]{8,}", x["adapter"]):
            raise ValueError(f"{name} 请提供已核实的 3′ 接头或 REMOVED")
        path = Path(x["fastq"]).resolve()
        # 不同名称的硬链接仍属于同一个原始文库。汇总时允许原始文件已离线。
        identity = path
        if path.is_file():
            stat = path.stat()
            identity = stat.st_dev, stat.st_ino
        if identity in paths:
            raise ValueError(f"文库输入重复 {path}")
        paths.add(identity)
    if not libs:
        raise ValueError("无文库")
    return libs


def check_library(row, registered):
    """10a–10e 都按同一份登记表核对，不从目录名推断身份。"""
    for field in ("library", "group", "umi", "structure", "adapter"):
        if row[field] != registered[field]:
            raise ValueError(f"{registered['library']} 的 {field} 与 libraries.tsv 不一致")


def newdir(folder):
    path = Path(folder)
    if path.exists():
        raise FileExistsError(f"{path} 已存在，请使用新目录，未覆盖")
    path.mkdir(parents=True)
    return path


def table(path, data):
    if not data:
        raise ValueError(f"没有可输出的行 {path}")
    save(path, " ".join(data[0]), data)
