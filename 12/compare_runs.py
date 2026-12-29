"""只读比较同一批输入的两次完整运行。每行一个交接表，差异或必需文件缺失时返回非零。"""
import argparse
import csv
from collections import Counter
from pathlib import Path


# 固定检查同一输入、同一命名和相同分析范围的结果。整行比较，保留重复次数。
REQUIRED = """
01-02/samples.tsv 01-02/01a_raw_qc/raw_qc_summary.tsv
01-02/01b_validation/adapters.tsv 01-02/02c_retention/read_fates.tsv 01-02/release.tsv
03a/01_genome/summary.tsv 03a/02_compare/versions.tsv 03a/main_reference.tsv
03b/check/databases.tsv 03b/check/shared.tsv
03c/counts/samples.tsv 03c/annotation/summary.tsv
04/inputs/samples.tsv 04/predictions/all/calls.tsv 04/comparison/duplex.tsv
05/05b/duplex.tsv 05/05c/id_map.tsv
06/06b/windows.tsv 06/06c/duplex.tsv
07/07a/mirna_sequences.tsv 07/07a/mirna_loci.tsv 07/07b/counts.tsv 07/07c/summary.tsv
08/08a/samples.tsv 08/08a/contrasts.tsv 08/08a/eligibility.tsv
08/08b/size_factors.tsv 08/08c/all.tsv
09/09a/mirnas.tsv 09/09a/transcripts.tsv 09/09c/sites.tsv 09/09c/pairs.tsv
09/09d/pairs_by_contrast.tsv
10/10e/summary.tsv 10/10e/degradome_evidence.tsv 10/10e/cleavage_sites.tsv 10/10e/cleavage_candidates.tsv
11/11a/coverage.tsv 11/11b/sets.tsv 11/11b/enrichment_results.tsv
11/11c/regulatory_network.tsv 11/11c/validation_priority.tsv
12/12a/miRNA_catalog.tsv 12/12a/miRNA_counts.tsv 12/12a/miRNA_DE.tsv
12/12a/target_annotation.tsv 12/12a/target_predictions.tsv 12/12a/observed_sites.tsv
12/12a/cleavage_candidates.tsv 12/12a/cleavage_sites.tsv 12/12a/degradome_evidence.tsv
12/12a/enrichment_results.tsv 12/12a/term_drivers.tsv 12/12a/regulatory_network.tsv
12/12a/validation_priority.tsv 12/12a/primary_pairs.tsv
""".split()
OPTIONAL = """
03d/comparison/rates.tsv 07/07d/duplex.tsv 08/08d/all.tsv 08/08e/stability.tsv
08/08f_samples/all.tsv 08/08f_references/all.tsv 08/normalization/stability.tsv
""".split()


def read_table(path):
    with path.open(encoding="utf-8", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(rows, [])
        if not header or not all(header) or len(set(header)) != len(header):
            raise ValueError(f"{path} 表头缺失或重复")
        counts = Counter()
        for line, row in enumerate(rows, 2):
            if len(row) != len(header):
                raise ValueError(f"{path} 第 {line} 行列数错误")
            counts[tuple(row)] += 1
    return header, counts


def linked_rows(path, header, counts):
    # PAREsnip2 的流水号可能随输出顺序改变。先核对本次引用，再用其完整记录替换编号。
    if path.name not in ("degradome_evidence.tsv", "validation_priority.tsv"):
        return counts
    source = path
    if path.name == "validation_priority.tsv":
        source = path.with_name("degradome_evidence.tsv")
        if path.parent.name == "11c":
            source = path.parents[2] / "10/10e/degradome_evidence.tsv"
    fields, evidence = read_table(source) if source != path else (header, counts)
    lib, rid = fields.index("library"), fields.index("record_id")
    index = {}
    for row, n in evidence.items():
        key = row[lib], row[rid]
        if not all(key) or n != 1 or key in index:
            raise ValueError(f"{source} 文库内记录号缺失或重复")
        index[key] = row
    common = [(header.index(k), i) for i, k in enumerate(fields) if k in header]
    linked = Counter()
    for row, n in counts.items():
        library, code = row[header.index("library")], row[header.index("record_id")]
        if not library and not code and row[header.index("evidence")] in ("E0", "NA"):
            linked[row] += n
            continue
        original = index.get((library, code))
        if original is None or any(row[j] != original[i] for j, i in common):
            raise ValueError(f"{path} 代表记录与降解证据不一致")
        values = list(row)
        values[header.index("record_id")] = original[:rid] + original[rid + 1:]
        linked[tuple(values)] += n
    return linked


def compare(left, right, optional=False):
    paths = (left, right)
    if optional and all(not p.exists() and not p.is_symlink() for p in paths):
        return "NOT_EVALUATED", "-", "-", "-", "-"
    if left.samefile(right):
        raise ValueError("两侧为同一文件，无法检验独立复跑")
    h1, a = read_table(left)
    h2, b = read_table(right)
    if h1 != h2:
        raise ValueError("列名或列顺序不同")
    x, y = linked_rows(left, h1, a), linked_rows(right, h2, b)
    lost, gained = sum((x - y).values()), sum((y - x).values())
    status = "MATCH" if a == b else "ID_ONLY"
    return ("DIFF" if lost or gained else status, sum(a.values()), sum(b.values()), lost, gained)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    args = parser.parse_args()
    csv.field_size_limit(64 * 1024 * 1024)
    failed = False
    print("path", "status", "baseline_rows", "candidate_rows", "only_baseline", "only_candidate", "reason", sep="\t")
    for name in REQUIRED + OPTIONAL:
        try:
            result = compare(args.baseline / name, args.candidate / name, name in OPTIONAL)
            print(name, *result, "-", sep="\t")
            failed |= result[0] == "DIFF"
        except (OSError, ValueError, csv.Error) as error:
            print(name, "ERROR", "-", "-", "-", "-", str(error), sep="\t")
            failed = True
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
