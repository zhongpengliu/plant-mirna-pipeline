"""可选的全量测序来源及质量诊断，所有输出周期按 FASTQ 的第 1 个碱基起算。"""
import csv
import sys
import gzip
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path("scripts").resolve()))

from fastq_io import RAW, read_samples, write_table
from quality_by_tile import UNKNOWN, cycle_metrics, scan
from tile_diagnosis import diagnose, impact, ranges

OUT = Path("optional_tiles")
THREADS = 6
KEYS = ["instrument", "run", "flowcell", "lane"]


def number(value):
    return round(float(value), 8) if np.isfinite(value) else "NA"


def cycle_rows(key, metrics):
    """保留原始计数，同时给出与相邻两个周期平均值的差。"""
    q = metrics["mean_Q"]
    pct = metrics["low_or_N_pct"]
    for c in range(len(q)):
        row = dict(key, cycle=c+1)
        for field, values in metrics.items():
            row[field] = number(values[c]) if values.dtype.kind == "f" else int(values[c])
        row["prev_Q"] = number(q[c-1]) if c else "NA"
        row["next_Q"] = number(q[c+1]) if c+1 < len(q) else "NA"
        middle = 0 < c < len(q)-1
        row["flank_Q_drop"] = number((q[c-1]+q[c+1])/2-q[c]) if middle else "NA"
        row["flank_low_rise_pp"] = number(pct[c]-(pct[c-1]+pct[c+1])/2) if middle else "NA"
        yield row


def combine(hists):
    result = np.zeros((max(map(len, hists)), 100), dtype=np.int64)
    for h in hists:
        result[:len(h)] += h
    return result


def summarize(key, tiles, sample_size):
    result = dict(key, tiles=len(tiles))
    for field in ["reads", "unassessed_reads", "watch_cells", "strong_cells",
                  "watch_exposed", "watch_hits", "watch_excess", "watch_no_background",
                  "strong_exposed", "strong_hits", "strong_excess", "strong_no_background"]:
        result[field] = sum(t[field] for t in tiles)
    result["sample_pct"] = number(100*result["reads"]/sample_size)
    for label in ["watch", "strong"]:
        result[label+"_tiles"] = sum(t[label+"_cells"] > 0 for t in tiles)
        result[label+"_excess"] = number(result[label+"_excess"])
        for item in ["exposed", "hits", "excess"]:
            field = label+"_"+item
            result[field+"_pct"] = number(100*result[field]/result["reads"])
    return result


def examine_source(key, keys, counts, masks, total, tables, handle, writer):
    # 所有比较限在同一样本、同仪器、同 Run、同 Flowcell、同 Lane 内。
    hists = [counts[k] for k in keys]
    bits = [masks[k] for k in keys]
    hist = combine(hists)
    source_size = int(hist[0, :94].sum())
    tables["source_cycle_quality"].extend(cycle_rows(key, cycle_metrics(hist)))
    data = [cycle_metrics(h) for h in hists]

    def matrix(field):
        return np.array([np.pad(m[field], (0, len(hist)-len(m[field]))) for m in data])

    d = diagnose(matrix("covered_reads"), matrix("mean_Q"), matrix("low_or_N"),
                 known=keys[0] != UNKNOWN)
    cache = {}
    tile_rows = []
    for i, k in enumerate(keys):
        tile_key = dict(key, tile=k[-1])
        size = int(data[i]["covered_reads"][0])
        assessed = d["assessable"][i]
        covered = int(data[i]["covered_reads"][np.flatnonzero(assessed)[0]]) if assessed.any() else 0
        stat = dict(tile_key, reads=size, sample_pct=number(100*size/total),
                    source_pct=number(100*size/source_size), unassessed_reads=size-covered,
                    unassessed_cycles=ranges(np.flatnonzero(~assessed[:len(hists[i])])))
        for label in ["watch", "strong"]:
            cycles = np.flatnonzero(d[label][i])
            stat[label+"_cycles"] = ranges(cycles)
            stat[label+"_cells"] = len(cycles)
            values = impact(bits[i], cycles, bits, d["normal"], cache)
            for field, value in zip(["exposed", "hits", "excess", "no_background"], values):
                stat[label+"_"+field] = number(value) if field == "excess" else value
        for c, row in enumerate(cycle_rows(tile_key, data[i])):
            if not assessed[c]:
                grade = "UNASSESSED"
            elif d["strong"][i, c]:
                grade = "STRONG"
            elif d["watch"][i, c]:
                grade = "WATCH"
            else:
                grade = "OK"
            background = d["background"][c]
            row.update(grade=grade, other_tiles=int(d["peers"][i, c]),
                       other_median_Q=number(d["reference_q"][i, c]),
                       Q_drop=number(d["drop"][i, c]),
                       other_median_low_pct=number(d["reference_pct"][i, c]),
                       low_rise_pp=number(d["rise"][i, c]),
                       normal_low_pct=number(background),
                       excess_vs_normal=number(row["low_or_N"]-background*row["covered_reads"]/100)
                       if d["watch"][i, c] else "NA",
                       exposed_sample_pct=number(100*row["covered_reads"]/total),
                       hits_sample_pct=number(100*row["low_or_N"]/total))
            if writer is None:
                writer = csv.DictWriter(handle, fieldnames=list(row), delimiter="\t", lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            if d["watch"][i, c]:
                tables["quality_anomaly"].append(row)
        tile_rows.append(stat)
    tables["tile_summary"].extend(tile_rows)
    tables["technical_source_summary"].append(summarize(key, tile_rows, total))
    return writer


def analyze(row):
    name = row["sample"]
    counts, masks, n_reads = scan(RAW / row["fastq"])
    hist = combine(list(counts.values()))
    metrics = cycle_metrics(hist)
    size = int(metrics["covered_reads"][0])
    # 与 01a 独立计数交叉检查。不同周期的覆盖度允许不同。
    observed = dict(reads=size, bases=metrics["covered_reads"].sum(), N_bases=metrics["N"].sum(),
                    N_reads=n_reads, Q30_bases=metrics["Q_ge30"].sum(), Q20_bases=hist[:, 20:94].sum())
    for field, value in observed.items():
        if int(row[field]) != value:
            raise ValueError(f"{name} 的 {field} 与 01a 不一致")
    tables = defaultdict(list)
    tables["sample_cycle_quality"].extend(cycle_rows(dict(sample=name), metrics))
    sources = defaultdict(list)
    for k in sorted(counts):
        sources[k[:4]].append(k)
    with gzip.open(OUT / "tile_cycle_quality" / f"{name}.tsv.gz", "xt", compresslevel=4) as handle:
        writer = None
        for source, keys in sources.items():
            key = dict(sample=name, **dict(zip(KEYS, source)))
            writer = examine_source(key, keys, counts, masks, size, tables, handle, writer)
    summary = summarize(dict(sample=name, group=row["group"]), tables["tile_summary"], size)
    unknown = sum(t["reads"] for t in tables["tile_summary"] if t["instrument"] == "UNKNOWN")
    summary.update(known_sources=len(sources)-int(UNKNOWN in counts), unknown_reads=unknown)
    if summary["reads"] != size or not (0 <= summary["watch_hits"] <= summary["watch_exposed"] <= size):
        raise ValueError(f"{name} 物理 Tile 统计不守恒")
    summary["review"] = "PASS"
    if summary["watch_cells"] or summary["unassessed_reads"] or row["review"] == "WARN":
        summary["review"] = "WARN"
    if summary["unassessed_reads"] == size:
        summary["review"] = "HOLD"
    tables["sample_impact"].append(summary)
    print(name, size, "reads", len(sources), "sources", len(counts), "tiles", summary["review"])
    return dict(tables), writer.fieldnames


def main():
    with Path("01a_raw_qc/raw_qc_summary.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    manifest = {r["sample"]:r for r in read_samples()}
    if not rows:
        raise ValueError("01a 未产生可诊断的样本")
    if any(r[k] != v for r in rows for k, v in manifest[r["sample"]].items()):
        raise ValueError("01a 样本表与当前输入不一致")
    (OUT / "tile_cycle_quality").mkdir()
    combined = defaultdict(list)
    with ProcessPoolExecutor(THREADS) as pool:
        for tables, columns in pool.map(analyze, rows):
            for name, part in tables.items():
                combined[name].extend(part)
    if not combined["quality_anomaly"]:
        with (OUT / "quality_anomaly.tsv").open("x") as f:
            f.write("\t".join(columns)+"\n")
    for name, rows in combined.items():
        if rows:
            write_table(OUT / f"{name}.tsv", rows)
    print("可选诊断完成，查看 sample_impact.tsv。没有过滤、剪切或调用后续步骤。")


if __name__ == "__main__":
    main()
