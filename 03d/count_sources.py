"""原样读取每个 Clean FASTQ。按物理测序来源计数，同一序列有多个名称也只计一次。"""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
import sys
import dnaio

from markers import (ROOT, DB, animal_reference, optional_panel, read_markers,
                     table, trace_cores, write_table)
sys.path.insert(0, str(ROOT/"01-02/scripts"))
from released_samples import released


def location(name):
    """Illumina 名称保留仪器、Run、Flowcell 和 Lane。其他格式不丢弃。"""
    code, space, comment = name.partition(" ")
    parts = code.split(":", 6)
    if len(parts) < 5 or not parts[0] or not parts[2] or not parts[1].isdigit() or not parts[3].isdigit():
        return "UNKNOWN", "NA", "NA"
    fields = comment.split(":", 3)
    index = fields[3].split()[0] if space and len(fields)==4 and fields[3].strip() else "NA"
    return ":".join(parts[:4]), parts[4], index


def count_file(path, classes, tags):
    totals, seq_counts = defaultdict(Counter), defaultdict(Counter)
    tiles, indices, lengths = defaultdict(Counter), defaultdict(Counter), defaultdict(Counter)
    with dnaio.open(path, mode="r", fileformat="fastq") as reads:
        for read in reads:
            source, tile, index = location(read.name)
            seq = read.sequence.upper().replace("U","T")
            dst = totals[source]
            dst[classes[seq]] += 1
            tile_row = tiles[source, tile]
            index_row = indices[source, index]
            length_row = lengths[source, len(seq)]
            tile_row["clean"] += 1
            index_row["clean"] += 1
            length_row["clean"] += 1
            if seq in tags:
                seq_counts[source][seq] += 1
                for name in tags[seq]:
                    dst[name] += 1
                    tile_row[name] += 1
                    index_row[name] += 1
                    length_row[name] += 1
    for row in totals.values():
        row["clean"] = row["genome"] + row["no_reference"] + row["other"]
    return totals, seq_counts, tiles, indices, lengths


def checks(sample, i, totals, seq_counts, expected, summary, upstream):
    combined = Counter()
    for row in totals.values():
        combined.update(row)
    name = sample["sample"]
    if combined["clean"] != int(sample["clean"]):
        raise ValueError(f"{name} 与 release.tsv 读数不符")
    for key, metric in [("clean","clean"),("genome","genome"),("no_reference","no_exact_reference"),
                        ("mature","mature_exact"),("star","star_exact")]:
        if combined[key] != summary.get((name,metric),0):
            raise ValueError(f"{name} 与 03c 的 {metric} 不符")
    for seq, ref in expected.items():
        if sum(counts[seq] for counts in seq_counts.values()) != ref[i]:
            raise ValueError(f"{name} 与 03c 的逐序列计数不符 {seq}")
    if upstream:
        measured = {key: v["clean"] for key,v in totals.items()}
        if measured != dict(upstream[name]):
            raise ValueError(f"{name} 与 02c 各来源读数不符")
    return [name, combined["clean"], len(totals), len(expected), "OK" if upstream else "NA","OK"]


def run(args):
    out = Path("counts")
    out.mkdir()
    base = ROOT / "01-02"
    samples = released(base)
    names = [x["sample"] for x in samples]
    annotation = ROOT / "03c/annotation"
    focus = optional_panel(args.focus, "name")
    extra = optional_panel(args.extra, "feature_id")
    classes, markers, expected = read_markers(annotation/"sources.tsv.gz", names, animal_reference(DB),
                                              extra, focus, trace_cores(args.cores), out)
    # 这些注释可并存，不把各列相加充当 Clean 总量。
    indicators = {1:"mature", 2:"star", 7:"animal", 8:"shared", 9:"plant_panel", 10:"extra"}
    tags = {}
    for seq, row in markers.items():
        tags[seq] = [name for i,name in indicators.items() if row[i]]
        if row[11]:
            tags[seq].append(row[11])
    measures = ["clean", *indicators.values(), *focus.values()]
    if len(set(measures+["genome","no_reference","other"])) != len(measures)+3:
        raise ValueError("关注序列名称重复或与统计列重名")
    summary = {(r["sample"],r["metric"]):int(r["reads"]) for r in table(annotation/"summary.tsv")}
    upstream = defaultdict(Counter)
    fates = base / "02c_retention/read_fates.tsv"
    if fates.exists():
        for r in table(fates):
            if r["result"] == "clean":
                src = "UNKNOWN" if r["source"] == "UNKNOWN:UNKNOWN:UNKNOWN:UNKNOWN" else r["source"]
                upstream[r["sample"]][src] += int(r["reads"])

    audit, counts, source_rows = [], [], []
    details = {"tile":[], "index":[], "length":[]}
    for i, row in enumerate(samples):
        name = row["sample"]
        totals, observed, tiles, indices, lengths = count_file(base/row["clean_fastq"], classes, tags)
        audit.append(checks(row,i,totals,observed,expected,summary,upstream))
        for source, data in sorted(totals.items()):
            source_rows.append([name,row["group"],source,data["genome"],data["no_reference"],
                                *[data[x] for x in measures]])
            counts.extend([name, source, seq, n] for seq,n in sorted(observed[source].items()))
        for field, rows in zip(details, [tiles,indices,lengths]):
            details[field].extend([name,source,unit,*[data[x] for x in measures]]
                                  for (source,unit),data in sorted(rows.items()))
        print(*audit[-1],flush=True)

    write_table(out/"source.tsv", "sample group source genome no_reference "+" ".join(measures),source_rows)
    write_table(out/"sequences.tsv", "sample source sequence reads",counts)
    for field, rows in details.items():
        write_table(out/(field+".tsv"), "sample source "+field+" "+" ".join(measures),rows)
    write_table(out/"audit.tsv","sample clean sources sequence_checks check_02c check_03c",audit)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--focus", help="name、sequence 两列的关注序列表")
    parser.add_argument("--extra", help="可选旧版 feature_id、sequence 表")
    parser.add_argument("--cores", help="可选 miRTrace detailed.tsv 中已观察的 20 nt 标记")
    run(parser.parse_args())
