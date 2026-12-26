"""可选的 03b 输入准备。select 选家族，merge 合并本地 FASTA。两项分别运行。"""
import gzip
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from common import fasta, settings

TYPES = ("Gene; rRNA;", "Gene; tRNA;", "Gene; snRNA;", "Gene; ribozyme;")


def selection(metadata):
    # Rfam 15.1 的 family.txt.gz，第 1、2、16、19 列。旧描述偶有非 UTF-8 字符。
    chosen = {}
    with gzip.open(metadata, "rt", errors="replace") as f:
        for line in f:
            row = line.rstrip("\r\n").split("\t")
            if len(row)<19 or not re.fullmatch(r"RF\d{5}", row[0]):
                raise ValueError("请核对 Rfam family.txt.gz 的版本及列顺序")
            if row[18].startswith(TYPES) and int(row[15])>0:
                if row[0] in chosen:
                    raise ValueError(f"家族重复 {row[0]}")
                chosen[row[0]] = (row[1], row[15], row[18])
    if not chosen:
        raise ValueError("没有选中家族")
    return chosen


def family_table(chosen):
    return "".join(f"{acc}\t{count}\t{kind}\n" for acc, (_,count,kind) in chosen.items())


def merge(chosen, folder, output):
    if output.exists():
        raise FileExistsError(output)
    # 磁盘排序避免把所有序列读入内存，保留每条序列的全部家族。
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        raw, ordered = Path(tmp)/"hits", Path(tmp)/"ordered"
        with raw.open("x") as out:
            for acc, (name, _, _) in chosen.items():
                for _, seq in fasta(folder/f"{acc}.fa.gz"):
                    seq = re.sub("[^ACGTN]", "N", "".join(seq.split()))
                    if not seq:
                        raise ValueError(f"{acc} 含空记录")
                    out.write(f"{acc};{name}\t{seq}\n")
        subprocess.run(["sort","-T",tmp,"-S","1G","-t","\t","-k2,2","-o",ordered,raw],
                       env={**os.environ,"LC_ALL":"C"}, check=True)
        with ordered.open() as src, gzip.open(output,"xt") as out:
            last, labels = "", []
            for line in src:
                label, seq = line.rstrip("\n").split("\t")
                if last and seq!=last:
                    out.write(f">{','.join(labels)}\n{last}\n")
                    labels = []
                if label not in labels:
                    labels.append(label)
                last = seq
            out.write(f">{','.join(labels)}\n{last}\n")


if __name__=="__main__":
    cfg = settings()["rfam"]
    picked = selection(cfg["family_table"])
    table = Path(cfg["families"])
    if sys.argv[1:]==["select"]:
        with table.open("x") as f:
            f.write(family_table(picked))
        print("核对家族数和清单",len(picked),table)
    elif sys.argv[1:]==["merge"]:
        if table.read_text()!=family_table(picked):
            raise ValueError("家族清单与元数据不一致")
        merge(picked,Path(cfg["fasta_dir"]),Path(cfg["fasta"]))
        print("合并完成，请核对带标签的 FASTA",cfg["fasta"])
    else:
        raise SystemExit("请单独选择 select 或 merge")
