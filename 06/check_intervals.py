"""可选复核。固定 04 BAM 和 06c 代表窗口，仅改变计数区间。输出不参与任何分级。"""
from collections import Counter
from pathlib import Path

from genomic import genomic
from grade import anchored
from tables import indexed, table, write


def measure(pairs, libraries, scope):
    # 复用 06b 的精确比对与两侧 10 nt，临时分组只在本函数内使用。
    sizes = {}
    for k, d in pairs.items():
        group = "L:"+d["locus_id"]
        if scope == "self":
            group = "D:"+k
        elif scope == "common" and d["conflict_id"]:
            group = "C:"+d["conflict_id"]
        sizes[k] = dict(d, locus_id=group)
    results = genomic(sizes, libraries)
    data = {(r["duplex_id"], r["sample"]):r for r in results}
    if len(data) != len(results) or data.keys() != {(k, s) for k in pairs for s in libraries}:
        raise ValueError((scope, "双臂与文库不完整"))
    return data


def flags(row, d, seqs):
    in_rep = row["sample"] in d["exact_samples"].split(",")
    placed = in_rep and int(row["strict"]) == int(row["exact_both"]) == 1
    located = placed and anchored(d, seqs, row) and int(row["all_reads"]) > int(row["opposite"])
    return int(placed), int(located)


def main():
    out = Path("interval_check")
    if out.exists():
        raise FileExistsError(out)
    pairs = indexed("06c/duplex.tsv","duplex_id")
    seqs = indexed("../05/05b/sequences.tsv","sequence_id")
    libs = indexed("06a/inputs/libraries.tsv","sample")
    scopes = ("original", "self", "common")
    # 原范围须先复现 06b 的逐库结果，防止 BAM 或样本表已换版。
    results = {s: measure(pairs, libs, s) for s in scopes}
    baseline = table("06b/genomic.tsv")
    keys = {(r["duplex_id"],r["sample"]) for r in baseline}
    if len(keys) != len(baseline) or keys != results["original"].keys():
        raise ValueError("原定位表与 BAM 记录不一致")
    for r in baseline:
        src = results["original"][r["duplex_id"],r["sample"]]
        if any(str(v) != r[k] for k,v in src.items() if k != "locus_id") or r["locus_id"] != pairs[r["duplex_id"]]["locus_id"]:
            raise ValueError((r["duplex_id"],r["sample"],"原定位区间无法复现"))
    rows, summary = [], []
    for key,d in pairs.items():
        info = dict(duplex_id=key,locus_id=d["locus_id"],conflict_id=d["conflict_id"],
                    representative=d["representative"],tier=d["tier"])
        for scope,data in results.items():
            counts = Counter()
            for s in libs:
                r, base = data[key,s], results["original"][key,s]
                placed, located = flags(r, d, seqs)
                counts["placed_n"] += placed
                counts["anchored_n"] += located
                counts["changed_denominator"] += r["all_reads"] != base["all_reads"]
                counts["changed_region"] += (r["left"],r["right"]) != (base["left"],base["right"])
                if any(r[k] != base[k] for k in ("exact_5p","exact_3p","near_5p","near_3p","unique_5p","unique_3p")):
                    raise ValueError((key,s,"扩大或缩小两侧区间时臂上读数改变"))
                rows.append(dict(duplex_id=key,sample=s,scope=scope,placed=placed,anchored=located,
                       **{k:r[k] for k in ("left","right","all_reads","opposite","p1","strict","near_shared","near_exclusive")}))
            info.update({scope+"_"+k:v for k,v in counts.items()})
        if any(int(d[k]) != info["original_"+k] for k in ("placed_n","anchored_n")):
            raise ValueError((key,"代表窗口复现库数不符"))
        n = 4 if d["long_review"] == "1" else 2
        info["support_changed"] = int(any(len({info[s+"_"+k] for s in scopes}) > 1 for k in ("placed_n","anchored_n")))
        info["threshold_changed"] = int(any(len({info[s+"_"+k] >= n for s in scopes}) > 1 for k in ("placed_n","anchored_n")))
        summary.append(info)
    out.mkdir()
    write(out/"summary.tsv",summary)
    write(out/"libraries.tsv",rows)
    print("双臂",len(summary),"文库",len(libs),"原范围逐项复现")
    for scope in scopes[1:]:
        print(scope,"区间变化的双臂",sum(bool(r[scope+"_changed_region"]) for r in summary),
              "同链分母变化的双臂",sum(bool(r[scope+"_changed_denominator"]) for r in summary))
    print("定位支持库数变化",sum(r["support_changed"] for r in summary),
          "跨过阈值",sum(r["threshold_changed"] for r in summary))
    print("区间复核结束。仅查看 interval_check/summary.tsv，不回写 06b 或 06c。")


if __name__ == "__main__":
    main()
