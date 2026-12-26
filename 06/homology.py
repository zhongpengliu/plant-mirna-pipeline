"""沿用旧版的无缺口近似匹配范围。保留等优参考，命中本身不改变证据等级。"""
import csv
from collections import defaultdict
from pathlib import Path

from tables import fasta


def distance(query, ref):
    # 代价 = 重叠区错配数 + 两端未对齐的碱基总数。位置偏移限 ±2。
    best = (4, 3)
    for shift in range(-2, 3):
        start, stop = max(0, -shift), min(len(query), len(ref)-shift)
        cost = len(query)+len(ref)-2*(stop-start)
        if cost > min(3, best[0]):
            continue
        mismatches = sum(query[i] != ref[i+shift] for i in range(start, stop))
        best = min(best, (cost+mismatches, mismatches))
    return best


def seeds(s):
    return {s[i:i+5] for i in range(len(s)-4)}


def nearest(query, ref, exact, index):
    if query in exact:
        return "identical", 0, [exact[query]]
    # 在上述距离限制下，至少 18 nt 的命中一定有连续 5 nt 相同。
    candidates = set().union(*(index[k] for k in seeds(query))) if len(query) >= 18 else ref.keys()
    best, hits = (4, 3), []
    for key in candidates:
        if abs(len(query)-len(ref[key])) > 3:
            continue
        score = distance(query, ref[key])
        if score[0] <= 3 and score[1] <= 2 and score <= best:
            if score < best:
                hits = []
                best = score
            hits.append(key)
    return ("similar", best[0], sorted(hits)) if hits else ("no_match", "", [])


def annotate(sequences):
    root = Path("../03b/miRNA")
    ref = fasta(root/"mature.fa")
    exact = {seq: key for key, seq in ref.items()}
    if not ref or len(ref) != len(exact):
        raise ValueError("请使用 03b 去重后的植物成熟体库")
    index = defaultdict(set)
    for key, seq in ref.items():
        for seed in seeds(seq):
            index[seed].add(key)
    results, matched = {}, set()
    for key, row in sequences.items():
        kind, cost, hits = nearest(row["sequence"], ref, exact, index)
        if row["mature_id"] and hits != [row["mature_id"]]:
            raise ValueError((key, "与 05b 的成熟体库编号不符"))
        matched.update(hits)
        results[key] = dict(sequence_id=key, sequence=row["sequence"], homology=kind,
                            distance=cost, mature_ids=",".join(hits), star_id=row["star_id"])
    names = defaultdict(set)
    with (root/"annotation.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["sequence_id"] in matched and r["role"] == "mature":
                names[r["sequence_id"]].add((r["source"], r["label"], r["family"]))
    if names.keys() != matched:
        raise ValueError("03b 参考编号与注释不符")
    for r in results.values():
        info = set().union(*(names[key] for key in r["mature_ids"].split(",") if key))
        r["databases"] = ",".join(sorted({db for db, _, _ in info}))
        r["labels"] = ",".join(sorted({name for _, name, _ in info if name}))
        r["families"] = ",".join(sorted({family for _, _, family in info if family}))
    return results
