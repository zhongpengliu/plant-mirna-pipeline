"""把精确候选臂与 03c 已有的完整序列计数相连。仅调查检出支持，不做归一化或表达检验。"""
import argparse
import csv
import gzip
from pathlib import Path

from collect import TOOLS, write
from readers import table


def query(path, names, wanted):
    # 03c 与 04 的样本列顺序可不同。按列名读取，并且只保存需要的候选行。
    found = {}
    with gzip.open(path, "rt") as f:
        fields = next(f).rstrip("\n").split("\t")
        if len(set(fields)) != len(fields):
            raise ValueError("03c 来源表的样本或字段重复")
        columns = [fields.index(s) for s in names]
        if sorted(fields[fields.index("te_full_loci")+1:]) != sorted(names):
            raise ValueError("03c 和 04 的样本集合不一致")
        if fields[1] != "sequence":
            raise ValueError("请提供 03c 的 sources.tsv.gz")
        for line in f:
            seq = line.split("\t", 2)[1]
            if seq not in wanted:
                continue
            if seq in found:
                raise ValueError(f"03c 中序列重复。{seq}")
            values = line.rstrip("\n").split("\t")
            r = dict(zip(fields, values, strict=True))
            nc = ",".join(sorted({e.split("/")[0] for k in ["forward_sources", "reverse_sources"]
                                  for e in r[k].split(",") if e}))
            annotation = [r["mature_id"], r["star_id"], r["genome_loci"], r["te_any_loci"], nc]
            found[seq] = annotation, {s: int(values[i]) for s, i in zip(names, columns)}
    return found


def losses(support, counts, groups, omissions):
    for label in omissions:
        removed = label.removeprefix("without_")
        for seq, row in sorted(support.items()):
            lost = set(row["all"].split(",")) - set(row[label].split(","))
            if row["all"] and not row[label]:
                lost.add("Union")
            for tool in (*TOOLS, "Union"):
                if tool not in lost:
                    continue
                values = counts[seq]
                other = [n for s, n in values.items() if s != removed]
                same = [n for s, n in values.items() if s != removed and groups[s] == groups[removed]]
                yield [removed, tool, seq, values[removed], sum(other), sum(n > 0 for n in other),
                       sum(same), sum(n > 0 for n in same), row["all"], row[label]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", type=Path, help="可选 TSV。sequence 列和关注标签列")
    parser.add_argument("--markers", type=Path, help="可选 03d counts/markers.tsv")
    args = parser.parse_args()
    samples = list(table("inputs/samples.tsv"))
    groups = {r["sample"]: r["group"] for r in samples}
    clean = {r["sample"]: int(r["clean"]) for r in samples}
    summary = [r for r in table("../03c/annotation/summary.tsv") if r["metric"] == "clean"]
    totals = {r["sample"]: int(r["reads"]) for r in summary}
    if (not groups or len(groups) != len(samples) or len(totals) != len(summary)
            or totals != dict(clean, ALL=sum(clean.values()))):
        raise ValueError("03c 和 04 样本重复、缺失或 Clean 总数不一致")
    names = list(groups)
    source = Path("comparison/arm_sequence.tsv")
    with source.open() as f:
        datasets = next(csv.reader(f, delimiter="\t"))[1:]
    support = {r["sequence"]: r for r in table(source)}
    extra = list(table(args.panel)) if args.panel else []
    labels = [f for f in extra[0] if f != "sequence"] if extra else []
    lookup = {r["sequence"]: [r[k] for k in labels] for r in extra}
    if len(lookup) != len(extra):
        raise ValueError("关注序列重复")
    animal = {}
    if args.markers:
        for r in table(args.markers):
            if r["metazoa_only"] == "1" or r["metazoa_shared"] == "1":
                animal[r["sequence"]] = "only" if r["metazoa_only"] == "1" else "shared"

    wanted = support.keys() | lookup.keys()
    evidence = query("../03c/annotation/sources.tsv.gz", names, wanted)
    columns = ["sequence", "clean_total", "detected_libraries", "mature_id", "star_id",
               "genome_loci", "te_any_loci", "nc_types", "metazoa_03d", *datasets, *names]
    rows, panel, counts = [], [], {}
    for seq in sorted(wanted):
        ann, values = evidence.get(seq, (["", "", "NA", "NA", ""], dict.fromkeys(names, 0)))
        counts[seq] = values
        label = animal.get(seq, "") if args.markers and seq in evidence else "NA"
        row = [seq, sum(values.values()), sum(n > 0 for n in values.values()), *ann, label,
               *(support.get(seq, {}).get(k, "") for k in datasets), *values.values()]
        rows.append(row)
        if seq in lookup:
            panel.append(lookup[seq]+row)
    out = Path("evidence")
    out.mkdir()
    write(out/"sequence_reads.tsv", columns, rows)
    if extra:
        write(out/"panel.tsv", labels+columns, panel)
    omitted = [s for s in datasets if s.startswith("without_")]
    write(out/"lost_support.tsv", "omitted tool sequence omitted_reads other_reads other_libraries "
          "same_group_reads same_group_libraries full_tools retained_tools",
          losses(support, counts, groups, omitted))
    print("候选或关注序列", len(wanted), "03c 实际检出", len(evidence))


if __name__ == "__main__":
    main()
