#!/usr/bin/env python3
"""03：按已核验的双臂窗口整理官方比对；相同成熟序列计一次，歧义 reads 不强制分配。"""

import argparse
import gzip
import re
import shutil
import tempfile
from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path

from _common import HERE, check_inputs, fasta, fasta_dict, require, table, write_table, project_context


def mapping_groups(path):
    """排序后的 Bowtie 文本：read编号、方向、前体编号、0-based起点、序列等。"""
    previous = ""
    with path.open() as handle:
        records = (line.rstrip("\r\n").split("\t") for line in handle if line.strip())
        for name, group in groupby(records, key=lambda fields: fields[0]):
            require(name > previous, "比对未按 read 编号排序或同编号分散出现")
            previous = name
            yield name, list(group)


def targets(sequence, hits, precursors, windows):
    """一个 read 的全部前体命中 → 去重后的成熟序列表达单位集合。"""
    found = set()
    for fields in hits:
        require(len(fields) >= 7 and fields[1] == "+", "Bowtie 输出格式错误或出现反向比对")
        name, offset = fields[2], int(fields[3])
        require(name in precursors and fields[4] == sequence and offset >= 0
                and precursors[name][offset:offset + len(sequence)] == sequence
                and (len(fields) == 7 or not fields[7]), "比对不是预期的零错配前体命中")
        for start, end, mature_id in windows[name]:
            if start <= offset and offset + len(sequence) <= end:
                found.add(mature_id)
    return found


def count(results):
    out = results / "final"
    require(not out.exists(), f"已有最终输出，不覆盖：{out}")
    check_inputs(results)
    reference = results / "reference"
    precursors = fasta_dict(reference / "precursors.fa")
    arms = table(reference / "arm_map.tsv")
    features = table(reference / "mature_features.tsv")
    statistics = table(results / "01_read_statistics.tsv")
    samples = [r["sample"] for r in statistics]
    require(samples and len(set(samples)) == len(samples), "文库名称为空或重复")
    require(len({r["code"] for r in statistics}) == len(samples), "文库码重复")
    dirs = list((results / "quantifier/expression_analyses").glob("expression_analyses_*"))
    require(len(dirs) == 1, "官方结果目录缺失或不唯一")
    # 软件使用的前体/双臂必须与 01 完全相同；不读取 native CSV 再相加。
    require(fasta_dict(dirs[0] / "precursor.converted") == precursors
            and fasta_dict(dirs[0] / "mature.converted") == fasta_dict(reference / "mature.fa"),
            "官方比对参考与 01 不一致")
    log = (dirs[0] / "bowtie_reads.out").read_text()
    processed = re.search(r"^# reads processed:\s*(\d+)", log, re.M)
    # 兼容 Bowtie 两种统计措辞；后续处理数、命中数和计数守恒检查仍保留。
    aligned = re.search(r"^# reads with at least one (?:reported )?alignment:\s*(\d+)", log, re.M)
    require(processed and int(processed[1]) == sum(int(r["unique_sequences"]) for r in statistics),
            "Bowtie 未处理全部无冗余 reads")
    require(aligned is not None, "Bowtie 缺少完整的比对统计")
    windows = defaultdict(list)
    for arm in arms:
        windows[arm["precursor_id"]].append((int(arm["window_start0"]), int(arm["window_end0"]), arm["mature_id"]))
    totals = {s: Counter() for s in samples}
    codes = {r["code"]: r["sample"] for r in statistics}
    matrix = {r["mature_id"]: Counter() for r in features}
    groups = iter(mapping_groups(results / "quantifier/reads.sorted.bwt"))
    current = next(groups, None)
    with tempfile.TemporaryDirectory(prefix=".counts-", dir=results) as temporary:
        stage = Path(temporary)
        with gzip.open(stage / "assigned_reads.tsv.gz", "wt") as assigned, gzip.open(stage / "ambiguous_reads.tsv.gz", "wt") as ambiguous:
            assigned.write("sample\tread_id\tread_seq\tabundance\tmature_id\n")
            ambiguous.write("sample\tread_id\tread_seq\tabundance\tpossible_mature_ids\n")
            previous = ""
            for name, sequence in fasta(results / "all.reads.fa"):
                match = re.fullmatch(r"([A-Z0-9]{3})_\d+_x([1-9]\d*)", name)
                require(match and match[1] in codes and name > previous, "无冗余 read 编号/排序不正确")
                sample, abundance, previous = codes[match[1]], int(match[2]), name
                totals[sample]["usable_reads"] += abundance
                totals[sample]["unique_sequences"] += 1
                require(current is None or current[0] >= name, f"出现未知 read 比对：{current[0] if current else ''}")
                if current is None or current[0] != name:
                    totals[sample]["unmapped_reads"] += abundance
                    continue
                found = targets(sequence, current[1], precursors, windows)
                totals[sample]["mapped_unique_sequences"] += 1
                current = next(groups, None)
                if len(found) == 1:
                    feature = next(iter(found))
                    require(feature in matrix, "比对关联了不存在的成熟序列")
                    matrix[feature][sample] += abundance
                    totals[sample]["assigned_reads"] += abundance
                    assigned.write(f"{sample}\t{name}\t{sequence}\t{abundance}\t{feature}\n")
                elif found:
                    totals[sample]["ambiguous_reads"] += abundance
                    ambiguous.write(f"{sample}\t{name}\t{sequence}\t{abundance}\t{','.join(sorted(found))}\n")
                else:
                    totals[sample]["mapped_other_reads"] += abundance
        require(current is None, "比对包含不在本轮输入中的 read")
        require(sum(r["mapped_unique_sequences"] for r in totals.values()) == int(aligned[1]),
                "比对记录与 Bowtie 报告数量不一致；可能是输出不完整")
        qc = []
        for row in statistics:
            sample, observed = row["sample"], totals[row["sample"]]
            require(observed["usable_reads"] == int(row["usable_reads"])
                    and observed["unique_sequences"] == int(row["unique_sequences"]), f"无冗余输入统计不一致：{sample}")
            categories = ("assigned_reads", "ambiguous_reads", "mapped_other_reads", "unmapped_reads")
            require(sum(observed[k] for k in categories) == observed["usable_reads"]
                    and sum(c[sample] for c in matrix.values()) == observed["assigned_reads"], f"计数总量不守恒：{sample}")
            qc.append({**row, **{k: observed[k] for k in categories},
                       "assigned_percent_clean": round(100 * observed["assigned_reads"] / int(row["clean_reads"]), 2)})
        write_table(stage / "mature_counts.tsv", ("mature_id", *samples),
                    [dict(mature_id=feature, **{s: values[s] for s in samples}) for feature, values in matrix.items()])
        write_table(stage / "count_statistics.tsv", tuple(qc[0]), qc)
        write_table(stage / "sample_metadata.tsv", ("sample", "group", "replicate"), statistics)
        for file in ("mature_features.tsv", "arm_map.tsv"):
            shutil.copy2(reference / file, stage / file)
        (stage / "mature.fa").write_text("".join(f">{r['mature_id']}\n{r['sequence']}\n" for r in features))
        (stage / "SUMMARY.txt").write_text(
            f"代表前体：{len(precursors)}\n双臂注释：{len(arms)}\n不同完整成熟序列：{len(features)}\n样本：{len(samples)}\n"
            "主矩阵：成熟臂窗口的原始整数计数；相同完整成熟序列共用一行。\n"
            "一个 read 仅命中一个表达单位时加一次 _xN；多个不同表达单位则标记歧义。\n"
            "参数：-g 0 -e 2 -f 5 -j；没有使用 -W 或 -U。\n"
            "不代表每个前体的真实转录量；零计数保留，不做 TPM/RPM 或低表达过滤。\n")
        stage.rename(out)
    print(f"03 完成：{len(features)} 个成熟序列表达单位 × {len(samples)} 个样本；整数计数已检查总量守恒")
    print(f"主矩阵：{out / 'mature_counts.tsv'}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path)
    args = parser.parse_args()
    default = Path(project_context()[0]["MIRNA_RUN_ROOT"]) / "modules/07_quantification/results" if args.results_dir is None else args.results_dir
    count(default.resolve())
