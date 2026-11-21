#!/usr/bin/env python3
"""03b：对候选成熟序列做统一的 Rfam / TE 污染标记（改进 H1）。

输入：
  --sources   模块 05 的 01_sources.tsv（四软件全部候选，含 arm1/arm2 序列与坐标）
  --rfam      非 miRNA ncRNA FASTA（可 .gz）；默认 $MIRNA_RFAM_FASTA，
              再退回 $MIRNA_SHARED_ROOT/references/rfam/15.1/ncRNA_rfam15_1.fa.gz
  --te-gff    TE 注释 GFF/GFF3；默认 $MIRNA_TE_GFF；为空时只警告并写入 SUMMARY
输出（--outdir，不覆盖已有文件）：
  contamination_flags.tsv   每个 source_id 一行：flag = PASS / EXCLUDE_Rfam / EXCLUDE_TE / EXCLUDE_Rfam_TE
                            另含 rfam_hit_family / rfam_hit_strand / rfam_hit_count（命中家族便于人工复核）
  CONTAMINATION_SUMMARY.txt 参数、参考文件 SHA256、计数与警告

规则（预先设定，不按结果调整）：
  Rfam：任一臂的整条成熟序列（U→T 后，长度 ≥ MIN_MATURE）在某条 Rfam 序列的正链或
        反向互补中作为连续子串精确出现 → EXCLUDE_Rfam。不做两端裁剪、不允许错配。
        命中家族写入 rfam_hit_family（形如 RF00001;5S_rRNA，多个以逗号连接）。
        旧版匿名头（>rfam15_1_*）仍可判定 EXCLUDE，但家族列为空，SUMMARY 会警告需重建。
  TE：任一臂基因组坐标与 TE 区间同染色体重叠 ≥1 nt → EXCLUDE_TE（不分链，保守）。
标记只用于下游分级（06b Tier）与可选排除；本脚本不删除候选，原始来源表不改。
"""
import argparse
import csv
import gzip
import hashlib
import os
import re
import sys
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path

MIN_MATURE = 16
COMP = str.maketrans("ACGTUN", "TGCAAN")
# 合并库匿名头：download_references / build_rfam15_1 旧版 >rfam15_1_000000001
ANON_HEADER = re.compile(r"^rfam15_1_\d+$", re.I)
# 新版头：RF00001;5S_rRNA 或 RF00001;5S_rRNA,RF00005;tRNA（可带前导 > 与空格后缀）
FAMILY_TOKEN = re.compile(r"(RF\d{5})(?:;([^,\s]+))?")


def fail(message):
    sys.exit(f"03b 污染过滤停止：{message}")


def opener(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def normalize_dna(seq):
    return seq.strip().upper().replace("U", "T")


def parse_header_families(header):
    """从 FASTA 头解析家族标签列表；匿名旧头返回 []。"""
    raw = header[1:].strip().split()[0] if header.startswith(">") else header.strip().split()[0]
    if not raw or ANON_HEADER.match(raw):
        return []
    labels = []
    for acc, name in FAMILY_TOKEN.findall(raw):
        labels.append(f"{acc};{name}" if name else acc)
    if labels:
        return labels
    # 非匿名、但也不像 RF 头：整段保留，便于自定义测试库
    return [raw]


def load_rfam(path):
    """载入 Rfam FASTA，构建正链拼接库 + 区间→家族 索引。

    返回 (db, ends, label_sets, n_records, n_with_family)。
    查询时对 query 与 rc(query) 在正链库上查找（等价于正/反向互补命中）。
    """
    chunks = []
    ends = []
    label_sets = []
    pos = 0
    n_with_family = 0
    seq_parts = []
    cur_labels = []

    def flush():
        nonlocal pos, n_with_family
        if not seq_parts:
            return
        seq = normalize_dna("".join(seq_parts))
        seq_parts.clear()
        if not seq:
            return
        labels = list(dict.fromkeys(cur_labels))  # 保序去重
        cur_labels.clear()
        chunks.append(seq)
        pos += len(seq)
        ends.append(pos)
        label_sets.append(labels)
        if labels:
            n_with_family += 1
        chunks.append("|")
        pos += 1

    with opener(path) as handle:
        for line in handle:
            if line.startswith(">"):
                flush()
                cur_labels.extend(parse_header_families(line))
            else:
                seq_parts.append(line.strip())
        flush()
    if not ends:
        fail(f"Rfam FASTA 为空：{path}")
    return "".join(chunks), ends, label_sets, len(ends), n_with_family


def hit_families(db, ends, label_sets, query):
    """返回 (family_labels_sorted, strand_label, hit_count)。

    strand_label: '+' / '-' / 'both' / ''。
    hit_count: 命中的不同家族标签数（无家族头的记录不计家族，但仍算命中）。
    """
    if len(query) < MIN_MATURE:
        return [], "", 0
    found = []  # (label_or_empty, strand)
    anon_hit = {"+": False, "-": False}

    def scan(q, strand):
        start = 0
        while True:
            i = db.find(q, start)
            if i < 0:
                break
            idx = bisect_right(ends, i)
            # i 落在分隔符上时不应匹配 DNA；防御性跳过
            if idx < len(ends) and i < ends[idx]:
                labels = label_sets[idx]
                if labels:
                    for lab in labels:
                        found.append((lab, strand))
                else:
                    anon_hit[strand] = True
            start = i + 1

    scan(query, "+")
    scan(query.translate(COMP)[::-1], "-")

    fam_strand = defaultdict(set)
    for lab, strand in found:
        fam_strand[lab].add(strand)
    families = sorted(fam_strand)
    strands = set()
    for s in fam_strand.values():
        strands |= s
    if anon_hit["+"]:
        strands.add("+")
    if anon_hit["-"]:
        strands.add("-")
    if not families and not strands:
        return [], "", 0
    if strands == {"+", "-"}:
        strand_label = "both"
    elif strands == {"+"}:
        strand_label = "+"
    elif strands == {"-"}:
        strand_label = "-"
    else:
        strand_label = ""
    # 匿名命中也算 count≥1，便于与 flag 对齐
    count = len(families) if families else (1 if strands else 0)
    return families, strand_label, count


def load_te(path):
    intervals = defaultdict(list)
    with opener(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 5:
                continue
            intervals[cols[0]].append((int(cols[3]), int(cols[4])))
    merged = {}
    for chrom, items in intervals.items():
        items.sort()
        out = []
        for s, e in items:
            if out and s <= out[-1][1] + 1:
                out[-1][1] = max(out[-1][1], e)
            else:
                out.append([s, e])
        merged[chrom] = ([s for s, _ in out], [e for _, e in out])
    return merged, sum(len(v) for v in intervals.values())


def overlaps_te(te, chrom, start, end):
    if chrom not in te:
        return False
    starts, ends = te[chrom]
    i = bisect_right(starts, end) - 1
    return i >= 0 and ends[i] >= start


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sources", type=Path, required=True)
    p.add_argument("--outdir", type=Path, required=True)
    p.add_argument("--rfam", default=os.environ.get("MIRNA_RFAM_FASTA", ""))
    p.add_argument("--te-gff", default=os.environ.get("MIRNA_TE_GFF", ""))
    a = p.parse_args()
    if not a.rfam:
        shared = os.environ.get("MIRNA_SHARED_ROOT", "")
        a.rfam = f"{shared}/references/rfam/15.1/ncRNA_rfam15_1.fa.gz" if shared else ""
    if not a.rfam or not Path(a.rfam).is_file():
        fail(f"缺少 Rfam FASTA（{a.rfam or '未配置'}）；请设置 MIRNA_RFAM_FASTA 或先在登录节点运行 bash setup.sh 04")
    if not a.sources.is_file():
        fail(f"缺少候选来源表：{a.sources}")
    a.outdir.mkdir(parents=True, exist_ok=True)
    flags_path, summary_path = a.outdir / "contamination_flags.tsv", a.outdir / "CONTAMINATION_SUMMARY.txt"
    for path in (flags_path, summary_path):
        if path.exists():
            fail(f"已有输出，不覆盖：{path}")
    warnings = []
    rfam_db, rfam_ends, rfam_labels, rfam_n, rfam_n_fam = load_rfam(a.rfam)
    if rfam_n_fam == 0:
        warnings.append(
            "WARNING: Rfam FASTA 头不含 RF#####;name（疑为旧版匿名 >rfam15_1_*）。"
            "仍按整条成熟序列精确匹配判定 EXCLUDE_Rfam，但 rfam_hit_family 为空。"
            "请运行 bash scripts/download_references.sh --rfam-only --force 重建带家族头的排除库。"
        )
        print(warnings[-1], file=sys.stderr)
    te, te_n = ({}, 0)
    if a.te_gff and Path(a.te_gff).is_file():
        te, te_n = load_te(a.te_gff)
    elif a.te_gff:
        fail(f"MIRNA_TE_GFF 已配置但文件不存在：{a.te_gff}")
    else:
        warnings.append("WARNING: MIRNA_TE_GFF 为空，未做 TE 过滤；TE 来源 siRNA 可能被误判为 novel miRNA。")
        print(warnings[-1], file=sys.stderr)
    with a.sources.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    out, counts = [], defaultdict(int)
    for row in rows:
        rfam_hit_arms, te_hit = [], []
        all_families, all_strands = [], set()
        hit_count_total = 0
        for arm in ("arm1", "arm2"):
            seq = normalize_dna(row.get(f"{arm}_seq", ""))
            families, strand, count = hit_families(rfam_db, rfam_ends, rfam_labels, seq)
            if strand:
                rfam_hit_arms.append(arm)
                all_families.extend(families)
                if strand == "both":
                    all_strands.update({"+", "-"})
                else:
                    all_strands.add(strand)
                hit_count_total += count
            try:
                s, e = int(row.get(f"{arm}_start", "")), int(row.get(f"{arm}_end", ""))
            except ValueError:
                continue
            if te and overlaps_te(te, row.get("chrom", ""), s, e):
                te_hit.append(arm)
        fam_uniq = sorted(dict.fromkeys(all_families))
        if all_strands == {"+", "-"}:
            strand_out = "both"
        elif all_strands == {"+"}:
            strand_out = "+"
        elif all_strands == {"-"}:
            strand_out = "-"
        else:
            strand_out = ""
        flag = "PASS"
        if rfam_hit_arms and te_hit:
            flag = "EXCLUDE_Rfam_TE"
        elif rfam_hit_arms:
            flag = "EXCLUDE_Rfam"
        elif te_hit:
            flag = "EXCLUDE_TE"
        counts[flag] += 1
        out.append(dict(
            source_id=row.get("source_id", ""), tool=row.get("tool", ""), chrom=row.get("chrom", ""),
            arm1_seq=row.get("arm1_seq", ""), arm2_seq=row.get("arm2_seq", ""),
            rfam_hit_arms=",".join(rfam_hit_arms),
            rfam_hit_family=",".join(fam_uniq),
            rfam_hit_strand=strand_out,
            rfam_hit_count=str(len(fam_uniq) if fam_uniq else (hit_count_total if rfam_hit_arms else 0)),
            te_hit_arms=",".join(te_hit), te_checked="YES" if te else "NO", flag=flag,
        ))
    fields = [
        "source_id", "tool", "chrom", "arm1_seq", "arm2_seq",
        "rfam_hit_arms", "rfam_hit_family", "rfam_hit_strand", "rfam_hit_count",
        "te_hit_arms", "te_checked", "flag",
    ]
    with flags_path.open("x", newline="") as handle:
        w = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    lines = [
        f"sources\t{a.sources}", f"candidates\t{len(rows)}",
        f"rfam_fasta\t{a.rfam}", f"rfam_sha256\t{sha256(a.rfam)}", f"rfam_records\t{rfam_n}",
        f"rfam_records_with_family\t{rfam_n_fam}",
        f"te_gff\t{a.te_gff or 'NONE'}", f"te_sha256\t{sha256(a.te_gff) if te else 'NA'}", f"te_intervals\t{te_n}",
        f"rule_rfam\tfull-length mature (U->T, >= {MIN_MATURE} nt) exact substring in Rfam seq or its RC; no end trimming",
        "rule_te\tarm overlaps TE interval >= 1 nt (strand-agnostic)",
    ]
    lines += [f"count_{k}\t{v}" for k, v in sorted(counts.items())] + warnings
    summary_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"03b 完成：{dict(counts)} → {flags_path}")


if __name__ == "__main__":
    main()
