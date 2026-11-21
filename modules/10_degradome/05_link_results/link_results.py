#!/usr/bin/env python3
"""将降解切割支持关联到09预测及08差异标签；保留每库、每转录本及两种计数口径。"""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
import sys
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from current_inputs import (
    MODULE_DIR, load_input_contract, validate_input_contract, digest_for_configured_path,
)
from manifest_identity import (
    ManifestIdentityError,
    resolve_recorded_path,
    roots_for_existing_paths,
    verify_source_manifest,
)
REFERENCE_FILES = ("sequences/mature.fa", "sequences/transcripts.fa", "tables/transcript_gene_map.tsv")


def _inputs():
    """运行时读取可配置输入契约；身份是已解析路径，不是目录名日期后缀。"""
    contract = load_input_contract()
    validate_input_contract(contract)
    return contract


def sha256(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def table(path, required=()):
    with Path(path).open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        if not fields or len(set(fields)) != len(fields) or not set(required) <= set(fields):
            raise ValueError(f"表头缺列或重复：{path}")
        records = list(reader)
    if any(None in row or None in row.values() for row in records):
        raise ValueError(f"表格列数不一致：{path}")
    return fields, records


def write(path, fields, records):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def contract_roots(root):
    """当前树根加上输入契约中已配置上游数据所属的工程根。"""
    contract = _inputs()
    return roots_for_existing_paths(
        (root, contract.prepare, contract.integrate, contract.differential),
        configured_roots=(root,),
    )


def verify_manifest(folder, sources, configured_roots=None):
    """复用上一步记录的实际来源；相对路径相对清单所属工程根解析，并保留哈希核验。"""
    try:
        return verify_source_manifest(
            folder,
            sources,
            configured_roots=configured_roots if configured_roots is not None else contract_roots(ROOT),
        )
    except ManifestIdentityError as error:
        raise ValueError(str(error))


def degradome_references(root, collected, collected_dir=None):
    """从04已核验的来源中读取02使用的参考；支持旧归档和自定义参考目录。"""
    hashes = collected["source_sha256"]
    prepared = []
    manifest = Path(collected_dir) / "sources.json" if collected_dir is not None else None
    for name in hashes:
        recorded = Path(name)
        if recorded.name != "sources.json":
            continue
        if manifest is not None:
            path = resolve_recorded_path(name, manifest, configured_roots=contract_roots(root))
        else:
            path = recorded if recorded.is_absolute() else Path(root) / recorded
        metadata = json.loads(path.read_text())
        if "reference_dir" in metadata and "output_sha256" in metadata:
            prepared.append(metadata)
    if len(prepared) > 1:
        raise ValueError("04来源包含多份02输入记录，无法确定所用参考")
    if prepared:
        metadata = prepared[0]
        reference = Path(metadata["reference_dir"])
        return {relative: metadata["source_sha256"][str(reference / relative)] for relative in REFERENCE_FILES}
    # 兼容只保留参考文件校验值的旧来源记录；路径可来自不同版本目录。
    references = {}
    for relative in REFERENCE_FILES:
        contract = _inputs()
        configured = contract.prepare / relative
        try:
            references[relative] = digest_for_configured_path(hashes, configured)
        except ValueError as exc:
            raise ValueError(f"无法确定降解组使用的参考：{relative}；{exc}")
    return references


def prediction_links(root, cleavage, sources, degradome_reference_hashes):
    """同一成熟序列—转录本与区间覆盖切割点分别记录，不能把两者混称同位点。"""
    contract = _inputs()
    base = contract.integrate
    if not (base / "complete.done").is_file():
        raise ValueError(f"请先完成09/03：{base}")
    normalization = base / "normalization.json"
    recorded = json.loads(normalization.read_text())["source_sha256"]
    for relative in REFERENCE_FILES:
        path = contract.prepare / relative
        actual = sha256(path)
        try:
            expected = digest_for_configured_path(recorded, path, actual_digest=actual)
        except ValueError as exc:
            raise ValueError(f"09/03与当前参考不是同一轮：{path}；{exc}")
        if expected != actual:
            raise ValueError(f"09/03与当前参考不是同一轮：{path}")
        if degradome_reference_hashes[relative] != actual:
            raise ValueError(f"预测与降解组使用的参考内容不同：{relative}；请使用同一套参考对应的结果")
        sources[str(path)] = actual
    sources[str(normalization)] = sha256(normalization)
    needed = {(r["mature_id"], r["transcript_id"]) for r in cleavage}
    pairs, intervals = {}, defaultdict(list)
    for filename, columns in (("target_pairs.tsv", ("mature_id", "transcript_id", "tools", "n_tools")),
                              ("target_sites.tsv", ("mature_id", "transcript_id", "target_start", "target_end", "tools"))):
        path = base / "final" / filename
        sources[str(path)] = sha256(path)
        # 只保留本次切割涉及的组合；不把几十万条预测复制到内存。
        with path.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if not set(columns) <= set(reader.fieldnames or ()):
                raise ValueError(f"09/03表头缺列：{path}")
            for row in reader:
                key = row["mature_id"], row["transcript_id"]
                if key not in needed:
                    continue
                if filename == "target_pairs.tsv":
                    if key in pairs:
                        raise ValueError(f"09/03组合重复：{key}")
                    pairs[key] = row
                else:
                    intervals[key].append(row)
    result = []
    for original in cleavage:
        row = dict(original)
        key = row["mature_id"], row["transcript_id"]
        pair = pairs.get(key)
        position = int(row["cleavage_position"])
        covered = [r for r in intervals[key] if int(r["target_start"]) <= position <= int(r["target_end"])]
        region_tools = sorted({tool for r in covered for tool in r["tools"].split(";") if tool})
        row.update(prediction_relation="REGION_COVERS_CLEAVAGE" if covered else "PAIR_ONLY" if pair else "NO_PREDICTION",
                   prediction_tools=pair["tools"] if pair else "", prediction_n_tools=pair["n_tools"] if pair else 0,
                   region_tools=";".join(region_tools), predicted_intervals_covering_cleavage=len(covered))
        # 改进 M3：evidence_tier —— 预测区间覆盖切割点且 PAREsnip2 类别 0–1 为最高层级；
        # 差异表达层级（+DE）由 differential/ 下各比较的 de_status 叠加解读。
        category = row.get("category", "")
        if category not in {"0", "1", "2", "3"}:
            raise ValueError(f"04切割记录的类别超出当前0–3范围：{category}")
        if covered and category in ("0", "1"):
            tier = "degradome_cat0_1"
        elif covered:
            tier = "degradome_cat2_3"
        elif pair:
            tier = "degradome_pair_only"
        else:
            tier = "degradome_no_prediction"
        row["evidence_tier"] = tier
        result.append(row)
    return result


def link_differential(root, records, output, sources, hit_fields):
    base = _inputs().differential
    roots = contract_roots(root)
    verify_manifest(base, sources, configured_roots=roots)
    comparison_path = root / "config/comparisons.tsv"
    _, comparisons = table(comparison_path, ("comparison", "numerator", "denominator"))
    digest = sha256(comparison_path)
    # 若上游清单也记录了同一相对配置，当前树文件必须与已核验哈希一致。
    recorded = [value for key, value in sources.items() if Path(key).name == "comparisons.tsv" and Path(key).parent.name == "config"]
    if recorded and digest not in recorded:
        raise ValueError(f"当前工程配置与已验收差异来源中的 comparisons.tsv 不一致：{comparison_path}")
    sources[str(comparison_path)] = digest
    by_mature = defaultdict(list)
    for record in records:
        by_mature[record["mature_id"]].append(record)
    summaries = []
    extra = ("degradome_libraries", "degradome_sites", "degradome_transcripts", "libraries_in_compared_conditions")
    for route in _inputs().routes:
        for comparison in comparisons:
            path = base / route / comparison["comparison"] / "features.tsv"
            fields, features = table(path, ("feature_id", "sequence_unit_id", "sequence", "de_status", "comparison", "numerator", "denominator"))
            sources[str(path)] = sha256(path)
            if len({r["feature_id"] for r in features}) != len(features):
                raise ValueError(f"差异表达行重复：{path}")
            if set(fields) & set(hit_fields):
                raise ValueError(f"差异注释与切割证据出现同名列，请显式确定含义：{path}")
            overview, linked = [], []
            for feature in features:
                if any(feature[k] != comparison[k] for k in ("comparison", "numerator", "denominator")):
                    raise ValueError(f"比较名称或方向不一致：{path}")
                hits = by_mature[feature["sequence_unit_id"]]
                if any(r["mature_sequence"] != feature["sequence"].upper().replace("U", "T") for r in hits):
                    raise ValueError(f"成熟序列内容不一致：{feature['feature_id']}")
                libraries = sorted({r["sample"] for r in hits})
                matched = sorted({r["sample"] for r in hits if r["srna_group"] in (comparison["numerator"], comparison["denominator"])})
                overview.append(dict(feature, degradome_libraries=";".join(libraries),
                    degradome_sites=len({(r["transcript_id"], r["cleavage_position"]) for r in hits}),
                    degradome_transcripts=len({r["transcript_id"] for r in hits}), libraries_in_compared_conditions=";".join(matched)))
                if feature["de_status"] in ("UP", "DOWN"):
                    for hit in hits:
                        linked.append(dict(hit, **feature,
                            within_compared_conditions="YES" if hit["srna_group"] in (comparison["numerator"], comparison["denominator"]) else "NO"))
            dest = output / route / comparison["comparison"]
            write(dest / "features.tsv", tuple(fields) + extra, overview)
            write(dest / "cleavage_sites.tsv", hit_fields + tuple(fields) + ("within_compared_conditions",), linked)
            summaries.append(dict(route=route, **comparison, differential_features=sum(r["de_status"] in ("UP", "DOWN") for r in features),
                differential_features_with_cleavage=sum(r["de_status"] in ("UP", "DOWN") and bool(r["degradome_libraries"]) for r in overview),
                differential_features_with_cleavage_in_compared_conditions=sum(
                    r["de_status"] in ("UP", "DOWN") and bool(r["libraries_in_compared_conditions"]) for r in overview),
                expanded_rows=len(linked)))
    write(output / "differential_summary.tsv", tuple(summaries[0]), summaries)


def run(root, collected, output):
    if output.exists() and any(output.iterdir()):
        raise ValueError(f"输出非空，请先保存已有结果：{output}")
    sources = {}
    collected_manifest = verify_manifest(collected, sources, configured_roots=contract_roots(root))
    reference_hashes = degradome_references(root, collected_manifest, collected_dir=collected)
    path = collected / "final/cleavage_sites.tsv"
    fields, raw = table(path, ("sample", "condition", "srna_group", "mature_id", "mature_sequence", "transcript_id", "cleavage_position"))
    sources[str(path)] = sha256(path)
    records = [dict(row, mature_id=name) for row in raw for name in row["mature_id"].split(";") if name]
    keys = [(r["sample"], r["mature_id"], r["transcript_id"], r["cleavage_position"]) for r in records]
    if len(set(keys)) != len(keys):
        raise ValueError("04切割关系重复；必须先完成04去重")
    records = prediction_links(root, records, sources, reference_hashes)
    extra = ("prediction_relation", "prediction_tools", "prediction_n_tools", "region_tools", "predicted_intervals_covering_cleavage", "evidence_tier")
    output.mkdir(parents=True, exist_ok=True)
    write(output / "all/cleavage_sites.tsv", tuple(fields) + extra, records)
    link_differential(root, records, output, sources, tuple(fields) + extra)
    if any(sha256(path) != digest for path, digest in sources.items()):
        raise ValueError("关联过程中输入变化，请停止并行重跑上游")
    (output / "sources.json").write_text(json.dumps(dict(source_sha256=sources,
        note="逐库描述切割支持；区间覆盖不等于精确切割位点一致；两条计数路线不是独立重复验证；UMI/5′建库结构待确认"), ensure_ascii=False, indent=2) + "\n")
    counts = Counter(r["prediction_relation"] for r in records)
    (output / "SUMMARY.txt").write_text(f"切割支持记录：{len(records)}\n预测关联：{dict(counts)}\n每条件一份降解库，不做降解组组间显著差异检验。\n")
    (output / "complete.done").write_text("degradome_prediction_differential_linking_only\n")
    print(f"05 关联完成：{output}；差异标签沿用08，未重新做差异分析。", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-dir", type=Path, default=ROOT)
    parser.add_argument("--collected-dir", type=Path)
    parser.add_argument("--outdir", type=Path, default=Path(__file__).resolve().parent / "results")
    args = parser.parse_args()
    root = args.project_dir.resolve()
    collected = (args.collected_dir or MODULE_DIR / "04_collect_results/results").resolve()
    try:
        run(root, collected, args.outdir.resolve())
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.exit(1, f"10/05 关联停止：{error}\n")


if __name__ == "__main__":
    main()
