#!/usr/bin/env python3
"""用 gffread 提取注释支持的剪接转录本，保留基因映射并报告 CDS/UTR 覆盖范围。"""

import argparse
import csv
import os
import shlex
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

SEGMENTS = {"exon", "cds", "utr", "five_prime_utr", "three_prime_utr"}


def require(condition, message):
    if not condition:
        raise SystemExit(message)


def write_table(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def union(intervals):
    """计算注释区间的并集；共享/重复的分段不重复计长度。"""
    merged = []
    for start, end in sorted(set(intervals)):
        if merged and start <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
        else:
            merged.append((start, end))
    return merged


def annotation(gff):
    """按 ID/Parent 读层级关系，属性顺序不影响解析；保留原始 ID。"""
    nodes, parts = {}, defaultdict(list)
    with gff.open() as handle:
        for line_number, line in enumerate(handle, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            require(len(fields) == 9, f"GFF3 第 {line_number} 行不是 9 列")
            chrom, _, feature, start, end, _, strand, _, attributes = fields
            start, end = int(start), int(end)
            require(0 < start <= end, f"GFF3 第 {line_number} 行坐标无效")
            attrs = dict(item.split("=", 1) for item in attributes.split(";") if "=" in item)
            parents = attrs.get("Parent", "").split(",") if attrs.get("Parent") else []
            if feature.lower() in SEGMENTS:
                for parent in parents:
                    parts[parent].append((feature.lower(), chrom, strand, start, end))
            elif attrs.get("ID"):
                name = attrs["ID"]
                require(name not in nodes, f"GFF3 特征 ID 重复：{name}")
                nodes[name] = dict(feature_type=feature, chrom=chrom, strand=strand, start=start,
                                   end=end, parents=parents, gene_id=attrs.get("gene_id", attrs.get("geneID", "")))
    return nodes, parts


def gene_for(name, nodes):
    """只沿原注释的父子关系找基因；不能用邻近的基因替代。"""
    if nodes[name]["gene_id"]:
        return nodes[name]["gene_id"], "ATTRIBUTE"
    pending, visited, genes = list(nodes[name]["parents"]), set(), set()
    while pending:
        parent = pending.pop()
        if parent in visited:
            continue
        visited.add(parent)
        if parent not in nodes:
            continue
        if nodes[parent]["feature_type"].lower().endswith("gene"):
            genes.add(parent)
        else:
            pending.extend(nodes[parent]["parents"])
    if len(genes) == 1:
        return next(iter(genes)), "PARENT_GENE"
    if not genes and len(nodes[name]["parents"]) == 1 and nodes[name]["parents"][0] not in nodes:
        return nodes[name]["parents"][0], "PARENT_ID_ONLY"
    return ",".join(sorted(genes)), "UNRESOLVED"


def describe(gff):
    nodes, parts = annotation(gff)
    candidates = set(parts) | {n for n, r in nodes.items()
                              if "rna" in r["feature_type"].lower() or "transcript" in r["feature_type"].lower()}
    metadata, blocks, excluded = {}, [], []
    for name in sorted(candidates):
        if name not in nodes or nodes[name]["feature_type"].lower().endswith("gene"):
            excluded.append(dict(transcript_id=name, reason="分段的 Parent 缺少对应转录本特征"))
            continue
        row = nodes[name]
        segments = parts[name]
        require(row["strand"] in ("+", "-"), f"转录本链方向未知：{name}")
        require(all(c == row["chrom"] and s == row["strand"] and row["start"] <= a <= b <= row["end"]
                    for _, c, s, a, b in segments), f"子分段染色体、链或范围与转录本不符：{name}")
        exons = [(a, b) for kind, _, _, a, b in segments if kind == "exon"]
        cds = union([(a, b) for kind, _, _, a, b in segments if kind == "cds"])
        utr = [(a, b) for kind, _, _, a, b in segments if "utr" in kind]
        selected = union(exons or [*cds, *utr])
        if not selected:
            excluded.append(dict(transcript_id=name, reason="没有 exon、CDS 或 UTR 分段；无法可靠剪接"))
            continue
        for a, b in cds:
            require(sum(max(0, min(b, y) - max(a, x) + 1) for x, y in selected) == b - a + 1,
                    f"CDS 没有完整落在转录本外显子内：{name}")
        length = sum(b - a + 1 for a, b in selected)
        cds_length = sum(b - a + 1 for a, b in cds)
        scope = "EXON_TRANSCRIPT" if exons else ("CDS_UTR_BLOCKS" if utr else "CDS_ONLY")
        context = ("NO_CDS" if not cds else "CDS_ONLY" if scope == "CDS_ONLY" else
                   "EXON_NON_CDS_PRESENT" if length > cds_length else "NO_NON_CDS_EXON")
        gene, mapping = gene_for(name, nodes)
        metadata[name] = dict(transcript_id=name, gene_id=gene, gene_mapping=mapping,
                              feature_type=row["feature_type"], chrom=row["chrom"], strand=row["strand"],
                              start=row["start"], end=row["end"], exon_count=len(selected), cds_length_nt=cds_length,
                              transcript_length_nt=length, non_cds_exonic_nt=length-cds_length,
                              utr_context=context, sequence_scope=scope, non_acgt_nt=0)
        # 负链按较大坐标→较小坐标排序，使转录本坐标始终从 5′端第 1 位开始。
        offset = 1
        for index, (a, b) in enumerate(sorted(selected, reverse=row["strand"] == "-"), 1):
            blocks.append(dict(transcript_id=name, block_index=index, genomic_start=a, genomic_end=b,
                               transcript_start=offset, transcript_end=offset + b - a))
            offset += b - a + 1
    require(metadata, "GFF3 中没有可导出的剪接转录本；请查看 exon/CDS/UTR 与 Parent 注释")
    return metadata, blocks, excluded


def extracted_fasta(path):
    records, name = {}, None
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                require(name not in records, f"gffread 输出转录本 ID 重复：{name}")
                records[name] = ""
            elif line.strip():
                require(name is not None, "gffread FASTA 缺少标题")
                records[name] += line.strip().upper().replace("U", "T")
    return records


def prepare(genome, gff, out, logs):
    require(genome.is_file() and gff.is_file(), f"参考文件缺失：{genome} 或 {gff}")
    metadata, blocks, excluded = describe(gff)
    sequence_dir, table_dir = out / "sequences", out / "tables"
    for folder in (sequence_dir, table_dir, logs):
        folder.mkdir(parents=True, exist_ok=True)
    (logs / "transcript_ids.txt").write_text("\n".join(metadata) + "\n")
    with tempfile.TemporaryDirectory(prefix=".transcripts-", dir=out) as temporary:
        raw = Path(temporary) / "transcripts.fa"
        command = ["gffread", str(gff), "-E", "--ids", str(logs / "transcript_ids.txt"),
                   "-g", str(genome), "-w", str(raw), "-o", os.devnull]
        print("提取剪接转录本：" + shlex.join(command), flush=True)
        with (logs / "gffread.log").open("w") as log:
            result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
        require(result.returncode == 0 and raw.is_file(), f"gffread 提取失败；请看 {logs / 'gffread.log'}")
        sequences = extracted_fasta(raw)
    require(set(sequences) == set(metadata),
            f"gffread 导出 ID 与注释不符；缺少：{sorted(set(metadata)-set(sequences))[:10]}；请看 gffread.log")
    for name, seq in sequences.items():
        require(len(seq) == metadata[name]["transcript_length_nt"], f"剪接序列长度与注释分段不符：{name}")
        require(set(seq) <= set("ACGTRYSWKMBDHVN"), f"转录本存在非核酸字符：{name}")
        metadata[name]["non_acgt_nt"] = sum(c not in "ACGT" for c in seq)
    (sequence_dir / "transcripts.fa").write_text("".join(f">{name}\n{sequences[name]}\n" for name in metadata))
    write_table(table_dir / "transcript_gene_map.tsv", tuple(next(iter(metadata.values()))), metadata.values())
    write_table(table_dir / "transcript_blocks.tsv", tuple(blocks[0]), blocks)
    write_table(table_dir / "transcripts_not_exported.tsv", ("transcript_id", "reason"), excluded)
    scopes = Counter(r["sequence_scope"] for r in metadata.values())
    contexts = Counter(r["utr_context"] for r in metadata.values())
    mature = sequence_dir / "mature.fa"
    mature_count = sum(line.startswith(">") for line in mature.open()) if mature.is_file() else 0
    summary = (f"全部成熟序列：{mature_count}\n剪接转录本：{len(metadata)}\n未导出注释：{len(excluded)}\n"
               f"基因映射待明确：{sum(r['gene_mapping'] == 'UNRESOLVED' for r in metadata.values())}\n"
               f"基因组：{genome}\n基因注释：{gff}\n"
               + "".join(f"sequence_scope {k}：{v}\n" for k, v in sorted(scopes.items()))
               + "".join(f"utr_context {k}：{v}\n" for k, v in sorted(contexts.items()))
               + "预测输入：sequences/mature.fa、sequences/transcripts.fa；保留全部序列和转录本异构体。\n"
               "CDS 外的外显子序列提示有非编码区；不能据此证明真实转录本末端完整。\n")
    (out / "SUMMARY.txt").write_text(summary)
    print(summary, end="", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genome", type=Path, required=True)
    parser.add_argument("--gff", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--logdir", type=Path, required=True)
    args = parser.parse_args()
    prepare(args.genome.resolve(), args.gff.resolve(), args.outdir.resolve(), args.logdir.resolve())
