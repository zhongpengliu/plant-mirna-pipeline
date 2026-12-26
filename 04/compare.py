"""04 描述性比较。同一工具前后比较、同一组合工具间比较。绝不据此筛选候选。"""
import argparse
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

from cohort import cohort, samples, select
from collect import TOOLS, read_calls, write
from readers import table


def keys(call):
    yield "first_sequence", call.first.seq
    yield "first_site", call.site(call.first)
    for arm in call.arms():
        yield "arm_sequence", arm.seq
        yield "arm_site", call.site(arm)
    if call.second:
        yield "duplex", call.duplex()


def index(calls):
    sets = {level: {t: set() for t in (*TOOLS, "Union")} for level in HEADERS}
    for c in calls:
        for level, key in keys(c):
            sets[level][c.tool].add(key)
            sets[level]["Union"].add(key)
    return sets


HEADERS = {
    "first_sequence": ["sequence"], "arm_sequence": ["sequence"],
    "first_site": "chrom strand start end sequence".split(),
    "arm_site": "chrom strand start end sequence".split(),
    "duplex": "chrom strand left_start left_end left_seq right_start right_end right_seq".split(),
}


def delta(left, right):
    both = len(left & right)
    n = len(left | right)
    return [len(left), len(right), both, len(left - right), len(right - left),
            round(100*both/len(left), 4) if left else "NA",
            round(100*both/n, 4) if n else "NA"]


def membership(group, key):
    return ",".join(t for t in TOOLS if key in group[t])


def compare(dest, sets, contrasts):
    overlaps, changes, agreement = [], [], []
    for unit, fields in HEADERS.items():
        all_keys = set()
        for name, data in sets.items():
            g = data[unit]
            all_keys.update(g["Union"])
            support = Counter(sum(key in g[t] for t in TOOLS) for key in g["Union"])
            agreement.append([name, unit, len(g["Union"]), *[support[n] for n in range(1, 5)]])
            for a, b in combinations(TOOLS, 2):
                overlaps.append([name, unit, a, b, *delta(g[a], g[b])])
        for a, b in contrasts:
            for t in (*TOOLS, "Union"):
                changes.append([a, b, unit, t, *delta(sets[a][unit][t], sets[b][unit][t])])
        rows = []
        for key in sorted(all_keys):
            if unit == "duplex":
                chrom, strand, low, high = key
                values = [chrom, strand, *low, *high]
            else:
                values = [key] if isinstance(key, str) else list(key)
            rows.append(values + [membership(v[unit], key) for v in sets.values()])
        write(dest/(unit+".tsv"), fields + list(sets), rows)
    counts = "n_left n_right shared only_left only_right kept_left_pct jaccard_pct"
    write(dest/"changes.tsv", "left right unit tool "+counts, changes)
    write(dest/"overlap.tsv", "cohort unit tool_left tool_right "+counts, overlaps)
    write(dest/"agreement.tsv", "cohort unit union one two three four", agreement)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--omit", nargs="+", default=[], help="已分别完成留一的样本名")
    parser.add_argument("--legacy", action="store_true", help="加入已核对的历史对照")
    args = parser.parse_args()
    if len(set(args.omit)) != len(args.omit):
        parser.error("留一样本名重复")
    names = samples()
    groups = {"all": names}
    contrasts = []
    for sample in args.omit:
        groups[cohort(sample)] = select(names, sample)
        contrasts.append(("all", cohort(sample)))
    if args.legacy:
        groups["legacy"] = names
        contrasts.append(("legacy", "all"))
    data, counts = {}, []
    for group, expected in groups.items():
        folder = Path("predictions")/group
        if [r["sample"] for r in table(folder/"libraries.tsv")] != expected:
            raise ValueError(f"文库不符。{group}")
        data[group] = index(read_calls(group))
        for r in table(folder/"counts.tsv"):
            counts.append([group, *r.values()])
    dest = Path("comparison")
    dest.mkdir()
    compare(dest, data, contrasts)
    write(dest/"counts.tsv", "cohort tool native_rows first_sequences first_sites exact_duplexes "
          "arm_sequences arm_sites missing_second_rows", counts)
    print("比较完成", *groups)


if __name__ == "__main__":
    main()
