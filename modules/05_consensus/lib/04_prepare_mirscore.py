#!/usr/bin/env python3
"""04：四款软件统一按不足 10 nt 补足侧翼；这里是唯一的评分窗口准备步骤。"""

import argparse
import csv
import hashlib
import shutil
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]  # 模块目录（本文件在 lib/）
GENOME = HERE.parent / "03_reference/results/genome.fa"
MIN_FLANK = 10  # 本项目的输入窗口设置，不是 miRScore 或生物学前体边界。
MIN_HAIRPIN = 50  # miRScore 0.3.7 对更短的提交序列直接判 Fail。

SOURCE_COLS = (
    "source_id", "tool", "original_id", "chrom", "strand", "coordinate_basis",
    "reported_interval", "start", "end", "precursor_seq", "arm1_start",
    "arm1_end", "arm1_seq", "arm2_start", "arm2_end", "arm2_seq",
    "samples", "source_note", "verify_status", "verify_reason",
)
MAP_COLS = (
    "mirscore_id", "locus_id", "source_ids", "tools", "original_ids", "chrom",
    "strand", "coordinate_bases", "reported_intervals", "source_start",
    "source_end", "source_seq", "source_len", "submitted_start", "submitted_end",
    "submitted_seq", "submitted_len", "added_5p_nt", "added_3p_nt", "added_nt",
    "source_offset_0based", "arm1_start", "arm1_end", "arm1_seq", "arm2_start",
    "arm2_end", "arm2_seq", "input_mature_arm", "input_star_arm", "samples",
    "p2_unique_ids", "window_origin", "minimum_flank_nt",
)
AUDIT_COLS = (
    "source_id", "locus_id", "decision", "mirscore_id", "source_len",
    "submitted_len", "added_nt", "source_offset_0based", "source_sha256",
    "submitted_sha256", "reason", "samples", "upstream_table",
    "upstream_coordinate_mode", "upstream_coordinate_shift_nt", "window_origin", "minimum_flank_nt",
)
SKIP_COLS = ("source_id", "locus_id", "tool", "original_id", "reason")


def read_tsv(path, required):
    if not path.is_file():
        raise SystemExit(f"缺少输入：{path}")
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = set(required) - set(reader.fieldnames or ())
        if missing:
            raise SystemExit(f"表头缺列 {sorted(missing)}：{path}")
        return list(reader)


def write_tsv(path, columns, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def digest(sequence):
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


class Genome:
    def __init__(self, path):
        self.path = path
        index = Path(f"{path}.fai")
        if not path.is_file() or not index.is_file():
            raise SystemExit(f"需要基因组 FASTA 及 .fai：{path}")
        if not shutil.which("samtools"):
            raise SystemExit("需要 samtools faidx 读取基因组")
        self.lengths = {}
        for line in index.read_text().splitlines():
            chrom, length, *_ = line.split("\t")
            self.lengths[chrom] = int(length)

    def transcript(self, chrom, strand, start, end):
        if chrom not in self.lengths or start < 1 or end > self.lengths[chrom] or start > end:
            raise SystemExit(f"基因组区间越界：{chrom}:{start}-{end}")
        result = subprocess.run(
            ["samtools", "faidx", str(self.path), f"{chrom}:{start}-{end}"],
            capture_output=True, text=True,
        )
        if result.returncode or not result.stdout.startswith(">"):
            raise SystemExit(f"不能读取基因组区间：{chrom}:{start}-{end}")
        seq = "".join(result.stdout.splitlines()[1:]).upper()
        if len(seq) != end - start + 1 or set(seq) - set("ACGT"):
            raise SystemExit(f"基因组区间长度或碱基异常：{chrom}:{start}-{end}")
        return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1] if strand == "-" else seq


def sources_and_loci(results_dir):
    sources = read_tsv(results_dir / "02_verified.tsv", SOURCE_COLS)
    if any("submitted_seq" in row for row in sources):
        raise SystemExit("02 表仍含旧评分窗口字段；请重跑新版 01–03，只传入原预测前体。")
    members = read_tsv(results_dir / "03_locus_members.tsv", ("locus_id", "source_id"))
    by_id = {row["source_id"]: row for row in sources}
    if len(by_id) != len(sources) or "" in by_id:
        raise SystemExit("02 来源表的 source_id 为空或重复")
    loci = {row["source_id"]: row["locus_id"] for row in members}
    verified = {source_id for source_id, row in by_id.items()
                if row["verify_status"] == "VERIFIED"}
    if (len(loci) != len(members) or any(not row["locus_id"] for row in members)
            or set(loci) != verified):
        raise SystemExit("03 位点成员表须为每条已核验来源指定且仅指定一个 locus_id")
    return by_id, loci


def validated_proposal(row, genome):
    """三款软件调用同一规则：复核原前体/候选臂，首次计算含侧翼窗口。"""
    label = row["source_id"]
    try:
        start, end = int(row["start"]), int(row["end"])
        arms = []
        for number in (1, 2):
            fields = [row[f"arm{number}_{part}"] for part in ("start", "end", "seq")]
            if any(fields):
                if not all(fields):
                    raise ValueError(f"第 {number} 条臂字段不完整")
                arms.append((int(fields[0]), int(fields[1]), fields[2].upper()))
    except ValueError as exc:
        raise SystemExit(f"已核验来源 {label} 的坐标无效：{exc}") from exc
    seq = row["precursor_seq"].upper()
    if (row["strand"] not in ("+", "-") or not arms or start < 1 or end < start
            or len(seq) != end - start + 1 or set(seq) - set("ACGT")):
        raise SystemExit(f"已核验来源 {label} 的前体或候选臂无效")
    if genome.transcript(row["chrom"], row["strand"], start, end) != seq:
        raise SystemExit(f"已核验来源 {label} 与当前参考基因组不一致")
    for number, (left, right, arm) in enumerate(arms, 1):
        offset = left - start if row["strand"] == "+" else end - right
        if (left < start or right > end or right < left or len(arm) != right - left + 1
                or seq[offset:offset + len(arm)] != arm):
            raise SystemExit(f"已核验来源 {label} 的第 {number} 条臂与前体不一致")
    new_start = start - max(0, MIN_FLANK - (min(a for a, _, _ in arms) - start))
    new_end = end + max(0, MIN_FLANK - (end - max(b for _, b, _ in arms)))
    return start, end, seq, new_start, new_end


def export(results_dir, outdir, genome):
    if outdir.exists():
        raise SystemExit(f"已有输出目录，不覆盖：{outdir}")
    sources, loci = sources_and_loci(results_dir)
    mapped, audited, skipped, hairpins, mature = [], [], [], [], []
    seen = {}

    for source_id in sorted(sources, key=lambda key: (loci.get(key, ""), key)):
        row, locus = sources[source_id], loci.get(source_id, "")
        origin = "MODULE05_GENOME"
        p2_id = source_id if row["tool"] == "miRDeep-P2" else ""
        provenance = {field: row.get(field, "") for field in (
            "samples", "upstream_table", "upstream_coordinate_mode", "upstream_coordinate_shift_nt")}
        provenance["window_origin"] = origin
        provenance["minimum_flank_nt"] = MIN_FLANK
        reason = ""
        if row["verify_status"] != "VERIFIED":
            reason = f"02 未通过核验：{row['verify_status']}；{row['verify_reason']}".rstrip("；")
        else:
            start, end, seq, new_start, new_end = validated_proposal(row, genome)
            if new_start < 1 or new_end > genome.lengths[row["chrom"]]:
                reason = f"染色体边界无法让已知候选臂两端各有 {MIN_FLANK} nt 侧翼"
            elif new_end - new_start + 1 < MIN_HAIRPIN:
                reason = (f"补足 {MIN_FLANK} nt 侧翼后仅 {new_end - new_start + 1} nt；"
                          f"miRScore 对短于 {MIN_HAIRPIN} nt 的前体直接判 Fail")
        if reason:
            skipped.append(dict(source_id=source_id, locus_id=locus, tool=row["tool"],
                                original_id=row["original_id"], reason=reason))
            audited.append(dict(source_id=source_id, locus_id=locus, decision="NOT_EXPORTED",
                                mirscore_id="", source_len=len(row["precursor_seq"]),
                                submitted_len="", added_nt="", source_offset_0based="",
                                source_sha256="", submitted_sha256="", reason=reason, **provenance))
            continue

        submitted = genome.transcript(row["chrom"], row["strand"], new_start, new_end)
        added_5p = start - new_start if row["strand"] == "+" else new_end - end
        added_3p = new_end - end if row["strand"] == "+" else start - new_start
        if submitted[added_5p:added_5p + len(seq)] != seq:
            raise SystemExit(f"提交序列未包含来源前体：{source_id}")
        signature = (locus, row["chrom"], row["strand"], start, end, seq,
                     new_start, new_end, submitted,
                     *(row[f"arm{n}_{part}"] for n in (1, 2) for part in ("start", "end", "seq")))
        if signature in seen:
            item = mapped[seen[signature]]
            for field, value in (("source_ids", source_id), ("tools", row["tool"]),
                                 ("original_ids", row["original_id"]),
                                 ("coordinate_bases", row["coordinate_basis"]),
                                 ("reported_intervals", row["reported_interval"])):
                item[field] += "," + value
            decision = "DEDUPLICATED"
            for field, value in (("samples", row["samples"]),
                                 ("p2_unique_ids", p2_id),
                                 ("window_origin", origin)):
                item[field] = ",".join(sorted(set(filter(None, (item[field] + "," + value).split(",")))))
        else:
            name = f"candidate_{len(mapped) + 1:06d}"
            item = dict(
                mirscore_id=name, locus_id=locus, source_ids=source_id,
                tools=row["tool"], original_ids=row["original_id"], chrom=row["chrom"],
                strand=row["strand"], coordinate_bases=row["coordinate_basis"],
                reported_intervals=row["reported_interval"], source_start=start,
                source_end=end, source_seq=seq, source_len=len(seq),
                submitted_start=new_start, submitted_end=new_end,
                submitted_seq=submitted, submitted_len=len(submitted),
                added_5p_nt=added_5p, added_3p_nt=added_3p,
                added_nt=added_5p + added_3p, source_offset_0based=added_5p,
                input_mature_arm="arm1", input_star_arm="arm2" if row["arm2_seq"] else "",
                samples=row["samples"], p2_unique_ids=p2_id,
                window_origin=origin, minimum_flank_nt=MIN_FLANK,
                **{f"arm{n}_{part}": row[f"arm{n}_{part}"]
                   for n in (1, 2) for part in ("start", "end", "seq")},
            )
            seen[signature] = len(mapped)
            mapped.append(item)
            hairpins.append(f">{name}\n{submitted}\n")
            # arm1 是上游给出的初始成熟候选；这里保留其身份供 miRScore 评分。
            # miRScore 可以据 reads 重排最终两臂，04 不为追求 Pass 交换输入。
            mature.append(f">{name}\n{row['arm1_seq'].upper()}\n")
            if row["arm2_seq"]:
                mature.append(f">{name}.star\n{row['arm2_seq'].upper()}\n")
            decision = "EXPORTED"
        audited.append(dict(source_id=source_id, locus_id=locus, decision=decision,
                            mirscore_id=item["mirscore_id"], source_len=len(seq),
                            submitted_len=len(submitted), added_nt=added_5p + added_3p,
                            source_offset_0based=added_5p, source_sha256=digest(seq),
                            submitted_sha256=digest(submitted), reason="", **provenance))

    outdir.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="mirscore_input_", dir=outdir.parent) as temp:
        stage = Path(temp)
        (stage / "hairpin.fa").write_text("".join(hairpins), encoding="ascii")
        (stage / "mature.fa").write_text("".join(mature), encoding="ascii")
        write_tsv(stage / "id_map.tsv", MAP_COLS, mapped)
        write_tsv(stage / "input_audit.tsv", AUDIT_COLS, audited)
        write_tsv(stage / "not_exported.tsv", SKIP_COLS, skipped)
        if outdir.exists():
            raise SystemExit(f"已有输出目录，不覆盖：{outdir}")
        stage.rename(outdir)
    print(f"02 来源 {len(sources)} 条；miRScore 输入 {len(mapped)} 条；未导出 {len(skipped)} 条。")
    print("输入 arm1 暂作 mature、arm2 暂作 star；此指定可能影响 miRScore 评分。")
    print(f"输出：{outdir}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, default=HERE / "results_v3")
    parser.add_argument("--genome-fasta", type=Path, default=GENOME)
    parser.add_argument("--outdir", type=Path, help="默认：<results-dir>/mirscore_input")
    args = parser.parse_args()
    export(args.results_dir, args.outdir or args.results_dir / "mirscore_input",
           Genome(args.genome_fasta))


if __name__ == "__main__":
    main()
