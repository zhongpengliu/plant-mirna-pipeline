#!/usr/bin/env python3
"""只整理官方候选：保留原序列、原坐标和逐文库来源，不追加预测或生物学筛选。"""

import argparse
import csv
import re
import shutil
from collections import Counter
from pathlib import Path


def read_table(path, required=()):
    """官方 .xls 是制表符文本；遇到缺列/坏行停止，不猜测或修补格式。"""
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or not set(required) <= set(fields):
            raise ValueError(f"表头缺列或重名：{path}")
        rows = list(reader)
    if not fields or any(None in row or None in row.values() for row in rows):
        raise ValueError(f"表格为空或行列数不一致：{path}")
    return fields, rows


def write_table(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def sequence(value, label):
    """核对 FASTA 可书写性，不转 T/U、不延长、不改碱基。"""
    if not re.fullmatch(r"[ACGTURYSWKMBDHVNacgturyswkmbdhvn]+", value):
        raise ValueError(f"非核酸序列：{label}")
    return value


def collect(run_dir, libraries_path, out_dir):
    if out_dir.exists():
        raise ValueError(f"整理目录已存在，拒绝覆盖：{out_dir}")
    if not (run_dir / "complete.done").is_file():
        raise ValueError("缺少 02 的完成标记；不能把失败现场当作预测结果。")
    raw = run_dir / "miRNA_identification"
    required = ("miRNA_ID", "Chr_ID", "Strand", "Precursor_Start", "Precursor_End",
                "Precursor_Seq", "Mature_Seq", "Star_Seq", "Mature_ARM", "Lib_Num", "Source", "Flag")
    fields, candidates = read_table(raw / "merged.miRNA.list.anno.rename.xls", required)
    if {"tool", "export_id"} & set(fields):
        raise ValueError("原表列名与整理附加列重名。")
    _, libraries = read_table(libraries_path, ("sample", "clean_fastq", "collapsed_fasta"))
    if not libraries or any(not r["sample"] for r in libraries) or len({r["sample"] for r in libraries}) != len(libraries):
        raise ValueError("来源表应有非空且不重复的样本。")
    if len({Path(r["collapsed_fasta"]).name for r in libraries}) != len(libraries):
        raise ValueError("来源表的计数 FASTA 文件名重复。")

    # 逐库表保留作者原始行；不凭成熟序列给合并候选猜测文库归属。
    calls, call_fields = [], None
    for library in libraries:
        file = raw / (Path(library["collapsed_fasta"]).name + ".bowtie.aln.sorted.tab.known.filter")
        current_fields, rows = read_table(file, ("Mature_Seq", "Star_Seq", "Precursor_Seq"))
        if call_fields is not None and call_fields != current_fields:
            raise ValueError(f"逐库表头不一致：{file}")
        call_fields = current_fields
        if {"sample", "source_file"} & set(call_fields):
            raise ValueError("逐库原表列名与整理附加列重名。")
        calls.extend({"sample": library["sample"], "source_file": str(file), **row} for row in rows)

    # 同一作者编号只能对应一份表格记录；不同基因组位置即使序列相同也不会在此去重。
    ids, precursors, arms = set(), [], []
    for row in candidates:
        original_id = row["miRNA_ID"]
        if not re.fullmatch(r"[A-Za-z0-9_.:-]+", original_id) or original_id in ids:
            raise ValueError(f"作者编号重复或不能安全用于 FASTA：{original_id}")
        ids.add(original_id)
        export_id = "sRNAminer_" + original_id
        row.update(tool="sRNAminer", export_id=export_id)
        precursors.append((export_id, sequence(row["Precursor_Seq"], original_id)))
        arms.append((export_id, sequence(row["Mature_Seq"], original_id)))
        # .star 仅沿用作者 Star_Seq；没有该序列时不推测、不凭空增加另一臂。
        if row["Star_Seq"] not in ("", "NA", "N/A", "-", "."):
            arms.append((export_id + ".star", sequence(row["Star_Seq"], original_id + ".star")))
    if not (raw / "miRNA.gff3").is_file():
        raise ValueError("缺少原始 GFF。")

    # 所有输入检查完成之后才开始写出整理文件；原始结果一直不动。
    out_dir.mkdir(parents=True)
    write_table(out_dir / "candidates.tsv", ["tool", "export_id", *fields], candidates)
    write_table(out_dir / "library_candidates.tsv", ["sample", "source_file", *call_fields], calls)
    for name, records in (("precursors.fa", precursors), ("mature.fa", arms)):
        with (out_dir / name).open("w", encoding="utf-8") as handle:
            for key, seq in records:
                handle.write(f">{key}\n{seq}\n")
    shutil.copyfile(raw / "miRNA.gff3", out_dir / "candidates.gff3")
    flags = dict(sorted(Counter(r["Flag"] for r in candidates).items()))
    summary = (f"官方合并候选：{len(candidates)}\n逐文库候选调用：{len(calls)}\n"
               f"前体 FASTA：{len(precursors)}\n候选臂 FASTA：{len(arms)}\n作者 Flag：{flags}\n"
               "原序列和坐标未修改；未核验 GFF 坐标，未补侧翼，未进行 miRScore 评分。\n"
               "这里是软件预测候选，不是本项目已确认的 miRNA。\n")
    (out_dir / "SUMMARY.txt").write_text(summary, encoding="utf-8")
    print(summary, end="")
    print(f"03 整理完成：{out_dir}")


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=here / "results/run")
    parser.add_argument("--libraries", type=Path, default=here / "inputs/libraries.tsv")
    parser.add_argument("--out-dir", type=Path, default=here / "results/collected")
    args = parser.parse_args()
    try:
        collect(args.run_dir.resolve(), args.libraries.resolve(), args.out_dir.resolve())
    except (OSError, ValueError) as error:
        parser.exit(1, f"03 停止：{error}\n")


if __name__ == "__main__":
    main()
