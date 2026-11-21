#!/usr/bin/env python3
"""将 08 已有差异结果关联到完整预测；两条计数路线分开，不重算差异或筛软件数。"""

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import tempfile

ROOT = Path(__file__).resolve().parents[3]
import sys
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from current_inputs import load_input_contract, validate_link_contract
from manifest_identity import digest_for_configured_path
FEATURES = ("feature_id", "sequence", "sequence_unit_id", "arm_ids", "precursor_ids", "predicted_by", "native_row")
STATS = ("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "direction")
META = ("comparison", "numerator", "denominator")
SAMPLE = ("sample", "group", "replicate")
TOOLS = ("TargetFinder", "psRobot", "sRNAminer", "TAPIR", "MiRNATarget")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_table(path, required, sources):
    sources.setdefault(path, sha256(path))
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        require(fields and len(fields) == len(set(fields)) and set(required) <= set(fields), f"表头缺列或重复：{path}")
        records = list(reader)
    require(all(None not in row and None not in row.values() for row in records), f"表格列数不完整：{path}")
    return fields, records


def indexed(records, key, label):
    result = {key(row): row for row in records}
    require(len(result) == len(records), f"编号或组合重复：{label}")
    return result


def write_table(path, fields, records):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def dna(value):
    return value.upper().replace("U", "T")


def number(value):
    if value in ("NA", "NaN"):
        return None
    parsed = float(value)
    require(math.isfinite(parsed), f"非有限统计值：{value}")
    return parsed


def _contract(root):
    contract = load_input_contract(root=root)
    validate_link_contract(contract)
    return contract


def references(root, sources):
    """通过实际序列和臂对应关系核对同轮，而不是只看编号相同。"""
    contract = _contract(root)
    base_prepare = contract.prepare
    base_integrate = contract.integrate
    fasta = base_prepare / "sequences/mature.fa"
    sources[fasta] = sha256(fasta)
    sequences, name = {}, None
    for line in fasta.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].strip()
            require(name and not any(c.isspace() for c in name) and name not in sequences, "成熟 FASTA 编号重复/非法")
            sequences[name] = ""
        elif line.strip():
            require(name is not None, "成熟 FASTA 缺少标题")
            sequences[name] += dna(line.strip())
    require(sequences and len(set(sequences.values())) == len(sequences)
            and all(seq and set(seq) <= set("ACGT") for seq in sequences.values()), "成熟 FASTA 为空、序列重复或非ACGT")
    _, records = read_table(base_prepare / "tables/mature_features.tsv", ("mature_id", "sequence", "length_nt"), sources)
    features = indexed(records, lambda r: r["mature_id"], "09 成熟序列说明表")
    require(set(features) == set(sequences) and all(dna(r["sequence"]) == sequences[n]
            and int(r["length_nt"]) == len(sequences[n]) for n, r in features.items()), "09 成熟 FASTA 和说明表不一致")
    _, records = read_table(base_prepare / "tables/mature_source_map.tsv",
                            ("arm_id", "precursor_id", "mature_id", "sequence"), sources)
    require(len({r["arm_id"] for r in records}) == len(records), "09 来源臂编号重复")
    arms = indexed(records, lambda r: (r["arm_id"], r["precursor_id"]), "09 来源臂")
    require({r["mature_id"] for r in records} == set(sequences) and all(
        dna(r["sequence"]) == sequences[r["mature_id"]] for r in records), "09 来源臂与成熟序列不一致")
    manifest = base_integrate / "normalization.json"
    sources[manifest] = sha256(manifest)
    prior = json.loads(manifest.read_text())["source_sha256"]
    require((base_integrate / "complete.done").is_file(), "请先完成 09/03 整合")
    for rel in ("sequences/mature.fa", "sequences/transcripts.fa", "tables/transcript_gene_map.tsv"):
        path = base_prepare / rel
        sources[path] = sha256(path)
        expected = digest_for_configured_path(prior, path, actual_digest=sources[path])
        require(expected == sources[path], f"09/03 与当前 09/01 不是同一轮：{path}")
    return sequences, arms


def targets(root, sequences, sources):
    """只读 03 final；保留其全部列，核对位点与转录本组合能相互对应。"""
    base = _contract(root).integrate / "final"
    site_fields, sites = read_table(base / "target_sites.tsv", ("mature_id", "transcript_id", "gene_id", "gene_mapping",
        "strand", "target_start", "target_end", "n_tools", "tools", "n_predictions"), sources)
    pair_fields, pairs = read_table(base / "target_pairs.tsv", ("mature_id", "transcript_id", "gene_id", "gene_mapping",
        "n_tools", "tools", "n_sites", "n_predictions"), sources)
    indexed(sites, lambda r: tuple(r[k] for k in ("mature_id", "transcript_id", "strand", "target_start", "target_end")), "03 位点")
    pair_index = indexed(pairs, lambda r: (r["mature_id"], r["transcript_id"]), "03 组合")
    accumulated = {}
    by_site, by_pair = defaultdict(list), defaultdict(list)
    for row in sites + pairs:
        tools = row["tools"].split(";")
        require(row["mature_id"] in sequences and row["transcript_id"] and len(tools) == len(set(tools))
                and set(tools) <= set(TOOLS) and len(tools) == int(row["n_tools"]) > 0
                and int(row["n_predictions"]) >= len(tools), "03 靶标编号或支持数不一致")
    for row in sites:
        require(row["strand"] == "+" and 1 <= int(row["target_start"]) <= int(row["target_end"]), "03 靶区间不合法")
        key = row["mature_id"], row["transcript_id"]
        require(key in pair_index and all(row[k] == pair_index[key][k] for k in ("gene_id", "gene_mapping")), "03 位点与组合注释不一致")
        value = accumulated.setdefault(key, dict(sites=0, predictions=0, tools=set()))
        value["sites"] += 1
        value["predictions"] += int(row["n_predictions"])
        value["tools"].update(row["tools"].split(";"))
        by_site[row["mature_id"]].append(row)
    require(set(accumulated) == set(pair_index), "03 位点和组合覆盖范围不一致")
    for key, row in pair_index.items():
        item = accumulated[key]
        require(int(row["n_sites"]) == item["sites"] and int(row["n_predictions"]) == item["predictions"]
                and set(row["tools"].split(";")) == item["tools"], "03 组合统计与位点不一致")
        by_pair[row["mature_id"]].append(row)
    return (site_fields, by_site), (pair_fields, by_pair)



def load_route_results():
    """从本模块 config/current_inputs.env 读取 08 主集合路径，默认只关联 from_03。"""
    cfg = Path(__file__).resolve().parents[1] / "config" / "current_inputs.env"
    routes = {}
    if cfg.is_file():
        for raw in cfg.read_text(encoding="utf-8").splitlines():
            line = raw.strip()
            if not line or line.startswith("#") or "=" not in line:
                continue
            key, value = line.split("=", 1)
            key, value = key.strip(), value.strip().strip('"').strip("'")
            if key.startswith("EIGHT_ROUTE_"):
                routes[key[len("EIGHT_ROUTE_"):].lower()] = Path(value)
            elif key == "EIGHT_FROM_03":
                routes["from_03"] = Path(value)
            elif key == "DIFFERENTIAL_ROUTES":
                allowed = {item.strip() for item in value.split(",") if item.strip()}
                routes["_allowed"] = allowed
    require("from_03" in routes, "09 配置缺少 EIGHT_FROM_03")
    allowed = routes.pop("_allowed", {"from_03"})
    require(allowed == {"from_03"} or allowed <= set(routes), "当前主分析只允许已配置的 from_03 路线")
    return routes


def route_results(root, route):
    """本轮主分析只关联集合 A 的 from_03 结果，路径由契约配置，可为绝对路径。"""
    contract = _contract(root)
    require(route in contract.routes, f"本轮 09 不关联 {route}")
    path = contract.eight_from_03
    require(path.is_dir(), f"缺少已配置的 08 结果：{path}")
    return path


def link_route(root, route, stage, sequences, arms, target_tables, config, sources):
    """核对一条计数路线，按每个比较保留完整状态，只展开既有 UP/DOWN 行。"""
    base = route_results(root, route)
    _, comparisons = read_table(base / "inputs/comparisons.tsv", META, sources)
    _, samples = read_table(base / "inputs/samples.tsv", SAMPLE, sources)
    require([tuple(r[k] for k in META) for r in comparisons] == config["comparisons"]
            and [tuple(r[k] for k in SAMPLE) for r in samples] == config["samples"], f"08 {route} 的样本/比较与当前配置不一致")
    _, features = read_table(base / "inputs/features.tsv", FEATURES, sources)
    annotation = indexed(features, lambda r: r["feature_id"], route + " 表达行")
    require(features and all(r["feature_id"] and r["sequence_unit_id"] in sequences
            and dna(r["sequence"]) == sequences[r["sequence_unit_id"]] for r in features), f"{route} 表达行与09成熟序列不一致")
    require({r["sequence_unit_id"] for r in features} == set(sequences), f"{route} 未覆盖当前全部成熟序列")
    if route == "from_03":
        require(all(r["feature_id"] == r["sequence_unit_id"] for r in features), "from_03 必须一条成熟序列一行")
        members = defaultdict(lambda: (set(), set()))
        for arm in arms.values():
            members[arm["mature_id"]][0].add(arm["arm_id"])
            members[arm["mature_id"]][1].add(arm["precursor_id"])
        require(all((set(r["arm_ids"].split(",")), set(r["precursor_ids"].split(","))) == members[r["sequence_unit_id"]]
                    for r in features), "from_03 成熟序列的来源臂/前体与09来源表不一致")
    else:
        keys = {(r["arm_ids"], r["precursor_ids"]) for r in features}
        require(keys == set(arms) and all(arms[r["arm_ids"], r["precursor_ids"]]["mature_id"] == r["sequence_unit_id"]
                for r in features), "from_02 官方臂与09来源表不一致")
    _, records = read_table(base / "differential/settings.tsv", ("parameter", "value"), sources)
    settings = {k: r["value"] for k, r in indexed(records, lambda r: r["parameter"], "08 参数").items()}
    require(settings.get("design") == "~group", "当前只支持已约定的独立生物重复 ~group")
    current_filter = "min_abs_log2FoldChange_shrunken" in settings
    if current_filter:
        minimum = float(settings["min_abs_log2FoldChange_shrunken"])
        filter_column, cutoff = "samples_ge_min_count", number(settings["prefilter_min_samples"])
        min_count = number(settings["prefilter_min_count"])
        require(min_count is not None and min_count.is_integer() and min_count > 0
                and cutoff is not None and 1 <= cutoff <= len(samples), "08 逐样本预过滤参数非法")
    else:
        minimum = float(settings["min_abs_log2FoldChange"])
        filter_column, cutoff = "total_count", number(settings["min_total_count"])
    alpha = float(settings["alpha"])
    require(0 < alpha < 1 and math.isfinite(minimum) and minimum >= 0, "08 显著性参数非法")
    require(cutoff is not None and cutoff >= 0 and cutoff.is_integer(), "08 预过滤参数非法")
    _, records = read_table(base / "differential/feature_filter.tsv",
                            ("feature_id", "total_count", filter_column, "retained"), sources)
    filters = indexed(records, lambda r: r["feature_id"], route + " 预过滤表")
    require(set(filters) == set(annotation), "08 预过滤表未覆盖全部表达行")
    for row in filters.values():
        total, count = number(row["total_count"]), number(row[filter_column])
        require(total is not None and total >= 0 and total.is_integer()
                and count is not None and count >= 0 and count.is_integer()
                and row["retained"] in ("TRUE", "FALSE"), "08 预过滤表内容非法")
        if current_filter:
            require(count <= len(samples) and total >= count * min_count, "08 达到门槛的样本数与总 count 不一致")
        require((count >= cutoff) == (row["retained"] == "TRUE"), "08 预过滤标签与保存的参数不一致")
    retained = {name for name, row in filters.items() if row["retained"] == "TRUE"}
    summaries = []
    for comparison in comparisons:
        folder = base / "differential" / comparison["comparison"]
        fields, all_rows = read_table(folder / "all.tsv", FEATURES + STATS, sources)
        all_index = indexed(all_rows, lambda r: r["feature_id"], str(folder))
        require(set(all_index) == retained, f"08 all.tsv 缺少保留行或混入预过滤行：{folder}")
        for name, row in all_index.items():
            require(all(dna(row[k]) == dna(annotation[name][k]) if k == "sequence" else
                        (row[k] or "NA") == (annotation[name][k] or "NA") for k in FEATURES), f"08 注释与输入不一致：{name}")
            values = {k: number(row[k]) for k in STATS if k != "direction"}
            require(all(values[k] is None or 0 <= values[k] <= 1 for k in ("pvalue", "padj")), f"08 概率范围非法：{name}")
            # 这里只核对08保存的标签是否自洽；不拟合模型、不计算新p值或调整阈值。
            p, lfc = values["padj"], values["log2FoldChange"]
            expected = "NOT_EVALUATED" if p is None else (("UP" if lfc > 0 else "DOWN")
                if lfc is not None and p < alpha and abs(lfc) >= minimum else "NOT_SIGNIFICANT")
            require(row["direction"] == expected, f"08 方向标签与已保存参数不一致：{name}")
        sig_fields, significant = read_table(folder / "significant.tsv", fields, sources)
        selected = indexed(significant, lambda r: r["feature_id"], str(folder / "significant.tsv"))
        require(sig_fields == fields and set(selected) == {n for n, r in all_index.items() if r["direction"] in ("UP", "DOWN")}
                and all(row == all_index[name] for name, row in selected.items()), f"08 显著子表与完整统计表不一致：{folder}")
        extra = ("de_status", "total_count", "retained", "n_target_sites", "n_target_transcripts")
        require(not set(fields) & set(META + extra) and all(not set(fields + list(META)) & set(header)
                for header, _ in target_tables), "输出列名与上游列名冲突")
        output = stage / route / comparison["comparison"]
        def feature_rows():
            for name, feature in annotation.items():
                row = all_index.get(name, {k: feature.get(k, "NA") for k in fields})
                row = dict(row, direction=row["direction"] if name in retained else "")
                unit = feature["sequence_unit_id"]
                yield dict(comparison, **row, de_status=row["direction"] if name in retained else "FILTERED_LOW_COUNT",
                    total_count=filters[name]["total_count"], retained=filters[name]["retained"],
                    n_target_sites=len(target_tables[0][1].get(unit, ())), n_target_transcripts=len(target_tables[1][1].get(unit, ())))
        write_table(output / "features.tsv", META + tuple(fields) + extra, feature_rows())
        counts = []
        for filename, (header, lookup) in zip(("target_sites.tsv", "target_pairs.tsv"), target_tables):
            write_table(output / filename, META + tuple(fields) + tuple(header),
                (dict(comparison, **feature, **target) for feature in significant
                 for target in lookup.get(feature["sequence_unit_id"], ())))
            counts.append(sum(len(lookup.get(r["sequence_unit_id"], ())) for r in significant))
        statuses = Counter(r["direction"] for r in all_rows)
        units = {r["sequence_unit_id"] for r in significant}
        with_targets = sum(bool(target_tables[1][1].get(r["sequence_unit_id"])) for r in significant)
        summaries.append(dict(route=route, **comparison, input_features=len(features), retained=len(retained),
            filtered_low_count=len(features) - len(retained), up=statuses["UP"], down=statuses["DOWN"],
            not_significant=statuses["NOT_SIGNIFICANT"], not_evaluated=statuses["NOT_EVALUATED"],
            differential_sequences=len(units), differential_features_with_targets=with_targets,
            differential_features_without_targets=len(significant) - with_targets,
            target_site_rows=counts[0], target_pair_rows=counts[1],
            unique_mature_transcript_pairs=sum(len(target_tables[1][1].get(unit, ())) for unit in units)))
        print(f"04 {route}/{comparison['comparison']}：显著表达行 {len(significant)}；关联靶位点行 {counts[0]}；关联转录本组合行 {counts[1]}", flush=True)
    return summaries, settings


def recorded_name(path, root):
    path = Path(path)
    try:
        return str(path.resolve().relative_to(Path(root).resolve()))
    except ValueError:
        return str(path.resolve())


def run(root):
    step = Path(__file__).resolve().parent
    out, sources = step / "results", {}
    require(not out.exists() and not out.is_symlink(), f"已有结果目录，不覆盖：{out}")
    _, records = read_table(root / "config/comparisons.tsv", META, sources)
    require(records and len({r["comparison"] for r in records}) == len(records) and all(
        re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", r["comparison"]) and r["numerator"] and r["denominator"]
        and r["numerator"] != r["denominator"] for r in records), "比较名称/方向为空、重复或非法")
    config = dict(comparisons=[tuple(r[k] for k in META) for r in records])
    _, records = read_table(root / "config/samples.tsv", SAMPLE, sources)
    require(records and all(all(r[k] for k in SAMPLE) for r in records)
            and len({r["sample"] for r in records}) == len(records)
            and len({(r["group"], r["replicate"]) for r in records}) == len(records), "当前样本或组内生物重复编号为空/重复")
    config["samples"] = [tuple(r[k] for k in SAMPLE) for r in records]
    groups = Counter(r["group"] for r in records)
    require(all(groups[a] >= 2 and groups[b] >= 2 for _, a, b in config["comparisons"]), "比较每组至少需两个独立生物重复")
    sequences, arms = references(root, sources)
    target_tables = targets(root, sequences, sources)
    summaries, settings = [], {}
    with tempfile.TemporaryDirectory(prefix=".link-", dir=step) as temporary:
        stage = Path(temporary)
        for route in ("from_03",):
            records, settings[route] = link_route(root, route, stage, sequences, arms, target_tables, config, sources)
            summaries.extend(records)
        require(all(sha256(path) == digest for path, digest in sources.items()), "读取期间输入变化，请勿同时运行08、09/01–03和本步")
        write_table(stage / "SUMMARY.tsv", tuple(summaries[0]), summaries)
        (stage / "sources.json").write_text(json.dumps(dict(source_sha256={recorded_name(p, root): digest for p, digest in sources.items()},
            differential_settings=settings, note="沿用08显著性标签；不重算统计、不筛软件数、不合并异构体；软件支持不是实验验证"), ensure_ascii=False, indent=2) + "\n")
        (stage / "complete.done").touch()
        require(not out.exists() and not out.is_symlink(), f"已有结果目录，不覆盖：{out}")
        stage.rename(out)
    print(f"09/04 完成：{out}；两条差异路线分开，未重跑预测或差异分析。", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-dir", type=Path, default=ROOT)
    args = parser.parse_args()
    try:
        run(args.project_dir.resolve())
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.exit(1, f"09/04 关联停止：{error}\n需要独立 08 集合 A 的 from_03 结果和本目录 09/03 完整结果；缺文件不是零命中。\n")
