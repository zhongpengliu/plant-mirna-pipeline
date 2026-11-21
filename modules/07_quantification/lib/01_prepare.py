#!/usr/bin/env python3
"""01：读取 06 最终代表，准备双臂参考；逐文库合并相同 reads，保留出现次数。"""

import argparse
import gzip
import re
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from _common import (HERE, ROOT, TOOLS, UPSTREAM, DOWNSTREAM, dna, fasta_dict,
                     require, sha256, table, write_table, project_context)


def references(final):
    """依据核验过的坐标定位双臂；不靠在前体中搜索第一次出现的位置。"""
    fields = ("final_name", "predicted_by", "chrom", "strand", "submitted_start", "submitted_end",
              "submitted_seq", "mature_start", "mature_end", "mature_seq", "other_start", "other_end", "other_seq")
    rows = table(final / "representatives.tsv", fields)
    sequences = {file: fasta_dict(final / file) for file in ("precursors.fa", "mature.fa", "other_arm.fa")}
    names = [r["final_name"] for r in rows]
    require(names and len(set(names)) == len(names), "06 最终代表为空或名称重复")
    require(all(set(s) == set(names) for s in sequences.values()), "06 表格与三个 FASTA 的编号不一致")
    require(all(re.fullmatch(r"[A-Za-z0-9_]+", n) for n in names), "前体编号仅允许字母、数字和下划线")
    require(not any(a in b for a in names for b in names if a != b), "前体编号互相包含，不能安全使用官方名称匹配")
    arms, precursors = [], {}
    for row in rows:
        name, seq = row["final_name"], dna(row["submitted_seq"])
        left, right = int(row["submitted_start"]), int(row["submitted_end"])
        require(row["strand"] in ("+", "-") and left > 0 and len(seq) == right - left + 1
                and set(seq) <= set("ACGT"), f"前体长度/碱基/坐标无效：{name}")
        require(sequences["precursors.fa"][name] == seq, f"06 前体 FASTA 与表格不一致：{name}")
        pair = []
        for role, file in (("mature", "mature.fa"), ("other", "other_arm.fa")):
            start, end = int(row[f"{role}_start"]), int(row[f"{role}_end"])
            arm_seq = dna(row[f"{role}_seq"])
            # 前体始终按转录方向书写；负链从较大的基因组坐标开始。
            offset = start - left if row["strand"] == "+" else right - end
            length = end - start + 1
            require(length > 0 and 0 <= offset and offset + length <= len(seq)
                    and len(arm_seq) == length and seq[offset:offset + length] == arm_seq
                    and sequences[file][name] == arm_seq, f"06 候选臂坐标/序列不一致：{name}；{role}")
            pair.append(dict(precursor_id=name, predicted_by=row["predicted_by"], chrom=row["chrom"],
                             strand=row["strand"], genomic_start=start, genomic_end=end, role=role,
                             sequence=arm_seq, start0=offset, end0=offset + length,
                             window_start0=max(0, offset - UPSTREAM),
                             window_end0=min(len(seq), offset + length + DOWNSTREAM)))
        pair.sort(key=lambda r: r["start0"])
        require(pair[0]["end0"] <= pair[1]["start0"], f"同一前体的双臂重叠：{name}")
        for arm, label in zip(pair, ("5p", "3p")):
            arm.update(arm=label, arm_id=f"{name}-{label}")
        precursors[name] = seq
        arms.extend(pair)
    groups = defaultdict(list)
    for arm in arms:
        groups[arm["sequence"]].append(arm)
    features = []
    for index, sequence in enumerate(sorted(groups), 1):
        members = groups[sequence]
        tools = {t for r in members for t in r["predicted_by"].split(",")}
        require(tools and tools <= TOOLS.keys(), f"未知来源软件：{tools}")
        prefix = "_".join(code for tool, code in TOOLS.items() if tool in tools)
        feature = f"{prefix}_SEQ{index:06d}"
        for arm in members:
            arm["mature_id"] = feature
        features.append(dict(mature_id=feature, sequence=sequence, length_nt=len(sequence),
                             predicted_by=",".join(t for t in TOOLS if t in tools),
                             precursor_count=len({r["precursor_id"] for r in members}),
                             arm_ids=",".join(sorted(r["arm_id"] for r in members))))
    return precursors, arms, features


def collapse(path, metadata, output):
    """仅为计算压缩相同序列；没有 UMI，不宣称去除 PCR 重复。"""
    counts, total, excluded = Counter(), 0, 0
    with gzip.open(path, "rt") as handle:
        while header := handle.readline():
            seq, plus, quality = handle.readline().strip(), handle.readline(), handle.readline().rstrip("\r\n")
            require(header.startswith("@") and plus.startswith("+") and seq and len(seq) == len(quality),
                    f"FASTQ 记录损坏：{path}，记录 {total + 1}")
            seq = dna(seq)
            total += 1
            if set(seq) <= set("ACGT"):
                counts[seq] += 1
            else:
                excluded += 1
    require(total > 0 and counts, f"文库为空或没有可比对的 ACGT reads：{path}")
    # 三字符文库码符合 quantifier 格式；定长序号保证 03 可顺序合并比对结果。
    sample, code = metadata["sample"], metadata["code"]
    for index, (sequence, count) in enumerate(sorted(counts.items()), 1):
        output.write(f">{code}_{index:09d}_x{count}\n{sequence}\n")
    return dict(sample=sample, code=code, group=metadata["group"], replicate=metadata["replicate"], fastq=str(path.resolve()),
                clean_reads=total, usable_reads=total - excluded, non_acgt_reads=excluded, unique_sequences=len(counts))


def prepare(final, results, samples):
    require(not (results / "reference").exists(), f"已有 01 参考：{results / 'reference'}；不重跑 01，按步骤继续")
    precursors, arms, features = references(final)
    require(samples and len({r["sample"] for r in samples}) == len(samples), "样本为空或重复")
    codes = [r["code"] for r in samples]
    require(len(set(codes)) == len(codes) and codes == sorted(codes)
            and all(re.fullmatch(r"[A-Z0-9]{3}", c) for c in codes), "文库码必须为唯一、递增的三位字母数字码")
    reads = [Path(row["clean_fastq"]) for row in samples]
    require(all(p.is_file() for p in reads), f"缺少 clean FASTQ：{[str(p) for p in reads if not p.is_file()]}")
    results.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".prepare-", dir=results) as temporary:
        stage = Path(temporary)
        reference = stage / "reference"
        reference.mkdir()
        (reference / "precursors.fa").write_text("".join(f">{n}\n{s}\n" for n, s in precursors.items()))
        (reference / "mature.fa").write_text("".join(f">{r['arm_id']}\n{r['sequence']}\n" for r in arms))
        write_table(reference / "arm_map.tsv", tuple(arms[0]), arms)
        write_table(reference / "mature_features.tsv", tuple(features[0]), features)
        with (stage / "all.reads.fa").open("w") as output:
            statistics = []
            for metadata, path in zip(samples, reads):
                print(f"01 处理 {metadata['sample']}：合并相同序列，保留出现次数", flush=True)
                statistics.append(collapse(path, metadata, output))
        write_table(stage / "01_read_statistics.tsv", tuple(statistics[0]), statistics)
        manifest = [dict(file=p.name if p.parent == stage else "reference/" + p.name, sha256=sha256(p))
                    for p in (stage / "all.reads.fa", stage / "01_read_statistics.tsv", *sorted(reference.iterdir()))]
        write_table(stage / "01_inputs.tsv", ("file", "sha256"), manifest)
        for path in stage.iterdir():
            path.rename(results / path.name)
    print(f"01 完成：{len(precursors)} 条前体、{len(arms)} 条臂注释 → {len(features)} 个成熟序列表达单位")
    print(f"输入准备完成：{results}；没有计算或改变前体结构")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--final-dir", type=Path)
    parser.add_argument("--results-dir", type=Path)
    args = parser.parse_args()
    config, samples = project_context()
    run_root = Path(config["MIRNA_RUN_ROOT"])
    prepare((args.final_dir or run_root / "modules/06_validation/results/final").resolve(),
            (args.results_dir or run_root / "modules/07_quantification/results").resolve(), samples)
