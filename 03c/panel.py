"""复核 03b 全部重叠序列。没有 Rfam 命中的记录单列为本物种参考新增。"""
from collections import Counter, defaultdict
from pathlib import Path
import csv
import gzip

from annotate import loci
from evidence import DB, join, table, write_table


def status(length, low, high, reads):
    if not low <= length <= high:
        if reads:
            raise ValueError("范围外序列出现非零计数")
        return "OUTSIDE"
    return "OBSERVED" if reads else "NOT_DETECTED"


def boundaries():
    # 以定位本身为单位。同一位置碰到多条注释，在每种边界描述下只计一次。
    groups = defaultdict(set)
    with gzip.open("context/regions.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            key = tuple(r[x] for x in ("mature_id", "library", "type", "tier", "relative",
                                       "overhang_5p", "overhang_3p"))
            groups[key].add((r["chrom"], r["start"], r["end"], r["strand"]))
    return [(*key, len(hits)) for key, hits in sorted(groups.items())]


def compare(mid, row, counts, expected, names):
    # 独立复数须逐样本一致，实际观察到的参考也要逐项核对其匹配方向和位置数。
    if counts != [int(row[s]) if row else 0 for s in names]:
        raise ValueError(f"独立计数不一致 {mid}")
    if row:
        for key, value in expected.items():
            if row[key] != str(value):
                raise ValueError(f"{mid} {key} 不一致 {row[key]} / {value}")


def run(out):
    samples = list(table("counts/samples.tsv"))
    low, high = int(samples[0]["min_length"]), int(samples[0]["max_length"])
    names = [r["sample"] for r in samples]
    panel = {r["mature_id"]: r for r in table(DB / "check/shared.tsv")}
    observed = {r["mature_id"]: r for r in table("annotation/miRNA_matches.tsv")
                if r["mature_id"] and (r["forward_sources"] or r["reverse_sources"])}
    direct = {r["mature_id"]: r for r in table("recount/counts.tsv")}
    placements = {r["mature_id"]: r for r in table("context/placements.tsv")}
    if not observed.keys() <= panel.keys() or not panel.keys() == direct.keys() == placements.keys():
        raise ValueError("清单中的 mature_id 与 03b 不符")
    links = defaultdict(set)
    for r in table("context/species.tsv"):
        links[r["mature_id"], r["strand"]].add(r["feature"])
    labels, families = defaultdict(set), defaultdict(set)
    for r in table(DB / "miRNA/annotation.tsv"):
        mid = r["sequence_id"]
        if mid in panel:
            labels[mid].add(r["label"])
            if r["family"]:
                families[mid].add(r["family"])

    rows, rpm, summaries = [], [], []
    for mid, ref in panel.items():
        seq, size = ref["sequence"], int(ref["length"])
        if direct[mid]["sequence"] != seq:
            raise ValueError(mid)
        values = [int(direct[mid][s]) for s in names]
        state = status(size, low, high, sum(values))
        align = placements[mid]
        p, m = int(align["plus"]), int(align["minus"])
        n, a, b = loci(seq, p, m, align["te_any"], align["te_full"])
        fw, rc = ref["forward_sources"], ref["reverse_sources"]
        origin = "added" if "/RF" not in fw + rc else "Rfam_present"
        direction = "both" if fw and rc else "forward" if fw else "reverse_only"
        check = dict(**ref, forward_features=join(links[mid, "+"]), reverse_features=join(links[mid, "-"]),
                     genome_plus=p, genome_minus=m, genome_loci=n, te_any_loci="NA" if a is None else a,
                     te_full_loci="NA" if b is None else b, cp_plus=align["cp_plus"], cp_minus=align["cp_minus"])
        compare(mid, observed.get(mid), values, check, names)
        rows.append([mid, seq, size, origin, state, sum(values), sum(v > 0 for v in values),
                     *values, direction, fw, rc, check["forward_features"], check["reverse_features"],
                     n, p, m, check["te_any_loci"], check["te_full_loci"], align["cp_plus"], align["cp_minus"],
                     join(families[mid]), join(labels[mid])])
        rpm.append([mid, seq, state] + ["NA" if state == "OUTSIDE" else f'{1e6 * v / int(r["clean"]):.6f}'
                                         for v, r in zip(values, samples, strict=True)])

    header = ("mature_id sequence length origin status total_reads detected_samples " + " ".join(names)
              + " direction forward_sources reverse_sources forward_features reverse_features genome_loci"
              " genome_plus genome_minus te_any_loci te_full_loci cp_plus cp_minus family labels")
    rows.sort(key=lambda x: (-x[5], x[0]))
    out.mkdir()
    write_table(out / "shared.tsv", header, rows)
    write_table(out / "added.tsv", header, (r for r in rows if r[3] == "added"))
    write_table(out / "rpm.tsv", "mature_id sequence status " + " ".join(names), rpm)
    write_table(out / "boundaries.tsv", "mature_id library type tier relative overhang_5p overhang_3p positions",
                boundaries())
    for i, sample in enumerate(samples):
        both = [r[7+i] for r in rows]
        new = [r[7+i] for r in rows if r[3] == "added"]
        summaries.append([sample["sample"], sample["clean"], sum(v > 0 for v in both), sum(both),
                          sum(v > 0 for v in new), sum(new)])
    write_table(out / "samples.tsv", "sample clean detected_shared reads_shared detected_added reads_added",
                summaries)
    print(len(rows)*len(samples), "sample counts verified")
    print(Counter((r[3], r[4]) for r in rows))
    print("shared", sum(r[5] for r in rows), "added", sum(r[5] for r in rows if r[3] == "added"))


if __name__ == "__main__":
    run(Path("panel"))
