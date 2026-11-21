#!/usr/bin/env python3
"""01：分别整理 07/02 官方 count 或 07/03 去重 count；保留注释和案例式 RPM。"""

import argparse
import csv
import hashlib
import sys
from collections import Counter
from decimal import Decimal, InvalidOperation
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]  # 模块目录（本文件在 lib/）
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
FEATURE_FIELDS = ("feature_id", "sequence", "sequence_unit_id", "arm_ids",
                  "precursor_ids", "predicted_by", "native_row")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def table(path, required):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        require(len(fields) == len(set(fields)) and set(required) <= set(fields), f"表头缺列或重复：{path}")
        rows = list(reader)
    require(rows and all(None not in r and None not in r.values() for r in rows), f"表为空或行列不完整：{path}")
    return rows


def integer(value):
    number = Decimal(value)
    require(number.is_finite() and number >= 0 and number == number.to_integral_value(),
            f"count 不是非负整数：{value}；不能把 RPM 或分权小数四舍五入输入")
    require(number <= 2_147_483_647, "count 超过 R 整数范围")
    return int(number)


def write(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def collect_native(quantification, native_file, metadata):
    """02：全部官方注释行保留；不按同名取第一行，也不把共享前体行相加。"""
    samples, codes = [r["sample"] for r in metadata], [r["code"] for r in metadata]
    paths = [native_file] if native_file else sorted((quantification / "quantifier").glob("miRNAs_expressed_all_samples_*.csv"))
    require(len(paths) == 1, "02 官方 CSV 缺失或有多轮文件；请用 --native-file 指定本轮绝对路径")
    rows = table(paths[0], ("#miRNA", "precursor", "read_count", "total", *codes, *(c + "(norm)" for c in codes)))
    arm_file = quantification / "reference/arm_map.tsv"
    arms = table(arm_file, ("arm_id", "precursor_id", "sequence", "mature_id", "predicted_by"))
    lookup = {(r["arm_id"], r["precursor_id"]): r for r in arms}
    require(len(lookup) == len(arms), "01 臂对照中的身份重复")
    counts, rpm, features, seen = [], [], [], Counter()
    for index, row in enumerate(rows, 1):
        key = row["#miRNA"], row["precursor"]
        require(key in lookup, f"官方 CSV 行不能对应 01 臂注释：{key}")
        arm = lookup[key]
        seen[key] += 1
        name = "@".join(key) + (f"#{seen[key]}" if seen[key] > 1 else "")
        values = {s: integer(row[c]) for s, c in zip(samples, codes)}
        require(sum(values.values()) == integer(row["read_count"]) == integer(row["total"]),
                f"官方汇总与样本计数不一致：{name}")
        counts.append(dict(feature_id=name, **values))
        normalized = {s: Decimal(row[c + "(norm)"]) for s, c in zip(samples, codes)}
        require(all(v.is_finite() and v >= 0 for v in normalized.values()), f"norm 非法：{name}")
        rpm.append(dict(feature_id=name, **normalized))
        features.append(dict(feature_id=name, sequence=arm["sequence"], sequence_unit_id=arm["mature_id"],
                             arm_ids=key[0], precursor_ids=key[1], predicted_by=arm["predicted_by"], native_row=index))
    require(set(seen) == set(lookup), "官方 CSV 未覆盖这轮参考的全部臂注释；不能与 03 当作同轮比较")
    denominators = {s: sum(r[s] for r in counts) for s in samples}
    require(all(denominators.values()), "有样本的官方成熟体总计数为零")
    # 当前 07 参数：两臂都在 -m；无 -s/-t/-W。norm 分母是累计成熟体计数，不是 clean 总量。
    for raw, normalized in zip(counts, rpm):
        for sample in samples:
            expected = Decimal(raw[sample]) * 1_000_000 / denominators[sample]
            require(abs(expected - normalized[sample]) <= Decimal("0.011"),
                    f"官方 norm 不符合本轮计数总量：{raw['feature_id']}，{sample}；请核对软件参数")
    return counts, rpm, features, denominators, [paths[0], arm_file]


def collect_merged(quantification, metadata):
    """03：原样保留成熟序列表达单位；按本路线全部计数总量生成案例式 RPM。"""
    samples = [r["sample"] for r in metadata]
    final = quantification / "final"
    count_file, feature_file = final / "mature_counts.tsv", final / "mature_features.tsv"
    rows = table(count_file, ("mature_id", *samples))
    annotations = table(feature_file, ("mature_id", "sequence", "predicted_by", "arm_ids"))
    lookup = {r["mature_id"]: r for r in annotations}
    names = [r["mature_id"] for r in rows]
    require(len(set(names)) == len(names) and len(lookup) == len(annotations) and set(names) == set(lookup),
            "03 计数与序列注释编号不一致或重复")
    arm_file = final / "arm_map.tsv"
    arms = table(arm_file, ("arm_id", "precursor_id", "mature_id"))
    counts = [dict(feature_id=r["mature_id"], **{s: integer(r[s]) for s in samples}) for r in rows]
    denominators = {s: sum(r[s] for r in counts) for s in samples}
    require(all(denominators.values()), "有样本的 03 已分配成熟序列总计数为零")
    rpm = [dict(feature_id=r["feature_id"], **{s: r[s] * 1_000_000 / denominators[s] for s in samples}) for r in counts]
    features = [dict(feature_id=n, sequence=lookup[n]["sequence"], sequence_unit_id=n,
                     arm_ids=lookup[n]["arm_ids"], predicted_by=lookup[n]["predicted_by"], native_row="",
                     precursor_ids=",".join(sorted({a["precursor_id"] for a in arms if a["mature_id"] == n}))) for n in names]
    return counts, rpm, features, denominators, [count_file, feature_file, arm_file]


def prepare(route, quantification, out, native_file, metadata=None, comparisons=None):
    require(not out.exists(), f"已有 01 输入，不覆盖：{out}；请续跑 02/03 或使用新的 --outdir")
    statistics_file = quantification / "01_read_statistics.tsv"
    statistics = table(statistics_file, ("sample", "code", "group", "replicate"))
    if metadata is None or comparisons is None:
        from project import load_samples, load_comparisons
        metadata = load_samples(ROOT) if metadata is None else metadata
        comparisons = load_comparisons(ROOT) if comparisons is None else comparisons
    require([(r["sample"], r["code"], r["group"], r["replicate"]) for r in statistics] ==
            [(r["sample"], r["code"], r["group"], str(r["replicate"])) for r in metadata], "07 文库标签与当前样本表不一致")
    validate_design(metadata, comparisons)
    sample_names = [r["sample"] for r in metadata]
    result = collect_native(quantification, native_file, metadata) if route == "from_02" else collect_merged(quantification, metadata)
    counts, rpm, features, denominators, sources = result
    samples = [{k: r[k] for k in ("sample", "group", "replicate")} for r in statistics]
    source_type = "official_mature_window_total" if route == "from_02" else "assigned_sequence_unit_total"
    out.mkdir(parents=True)
    write(out / "counts.tsv", ("feature_id", *sample_names), counts)
    write(out / "rpm.tsv", ("feature_id", *sample_names), rpm)
    write(out / "features.tsv", FEATURE_FIELDS, features)
    write(out / "samples.tsv", ("sample", "group", "replicate"), samples)
    write(out / "comparisons.tsv", ("comparison", "numerator", "denominator"), comparisons)
    write(out / "rpm_denominators.tsv", ("sample", "denominator_count", "definition"),
          [dict(sample=s, denominator_count=denominators[s], definition=source_type) for s in sample_names])
    write(out / "source_files.tsv", ("file", "sha256"),
          [dict(file=str(p.resolve()), sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in [*sources, statistics_file]])
    (out / "README.txt").write_text(
        f"路线：{route}；表达行：{len(counts)}；样本：{len(samples)}。\n"
        "counts.tsv 是 DESeq2 输入；rpm.tsv 仅用于案例式绘图，不能用于差异检验。\n"
        f"RPM 分母：{source_type}；全部行的计数总量，先于低表达过滤计算；不是 clean reads 总量。\n"
        "使用样本表中的独立生物重复；比较方向见 comparisons.tsv；模型为 ~group。\n", encoding="utf-8")
    print(f"01 {route}：{len(counts)} 行 × {len(samples)} 样本；count 与案例式 RPM 分开保存：{out}")


def validate_design(metadata, comparisons):
    names = [r["sample"] for r in metadata]
    codes = [r["code"] for r in metadata]
    require(names and len(set(names)) == len(names) and len(set(codes)) == len(codes), "样本名或文库码重复/为空")
    groups = Counter(r["group"] for r in metadata)
    require(all(r.get("batch", "").upper() in ("", "UNKNOWN", "NA", "NONE") for r in metadata), "当前只支持独立生物重复 ~group，不支持 batch 模型")
    require(len({(r["group"], str(r["replicate"])) for r in metadata}) == len(metadata), "组内独立生物重复编号重复")
    require(comparisons and len({r["comparison"] for r in comparisons}) == len(comparisons), "比较为空或名称重复")
    for row in comparisons:
        require(row["numerator"] != row["denominator"] and all(groups[g] >= 2 for g in (row["numerator"], row["denominator"])),
                f"每个被比较组至少需要两个独立生物重复：{row['comparison']}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--route", choices=("from_02", "from_03"), required=True)
    parser.add_argument("--quantification-dir", type=Path)
    parser.add_argument("--native-file", type=Path, help="有多轮 02 CSV 时明确指定，禁止自动挑最新")
    parser.add_argument("--outdir", type=Path, help="默认：本路线/results/inputs")
    args = parser.parse_args()
    try:
        from project import settings
        run_root = Path(settings(ROOT)["MIRNA_RUN_ROOT"])
        prepare(args.route, (args.quantification_dir or run_root / "modules/07_quantification/results").resolve(),
                (args.outdir or run_root / "modules/08_differential_expression" / args.route / "results/inputs").resolve(),
                args.native_file.resolve() if args.native_file else None)
    except (ValueError, OSError, InvalidOperation) as error:
        parser.exit(1, f"01 未完成：{error}\n")
