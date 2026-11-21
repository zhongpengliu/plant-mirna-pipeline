#!/usr/bin/env python3
"""01b 建库结构自动检测：抽样原始 FASTQ，逐样本运行检测器插件，输出 library_structure.json。

只读原始 FASTQ，不改数据。判定规则（阈值都在 config/config.yaml）：
- library_structure: auto —— 每个样本由检测器打分；全部样本判定一致才采用。
  任一样本冲突、证据不足或样本间结论不同：写 library_structure.failed.json，退出码 3，不写正式 json。
- library_structure: <类型> —— 手动覆盖：仍检测并记录证据；与检测不一致只警告，退出码 0。

用法：
  python3 detect.py                       # 读当前工程 samples.tsv / project.env / config.yaml
  python3 detect.py --sample S1=/abs/S1.fq.gz --sample S2=/abs/S2.fq.gz --outdir /tmp/x [--config c.yaml]
"""
import argparse
import copy
import csv
from datetime import datetime
import gzip
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]  # 本文件在 modules/01b_library_structure/lib/
DETECTOR_DIR = HERE / "detectors"
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(DETECTOR_DIR))
import pipeline_config  # noqa: E402
from _common import ReadSample  # noqa: E402
from library_structure import MODULE, valid_adapter  # noqa: E402
from project import load_samples, module_outdir, settings as project_settings  # noqa: E402

SCHEMA_VERSION = "1.0"
GLOBAL_DEFAULTS = {"sample_reads": 300000, "skip_reads": 0, "min_reads": 20000, "min_score": 0.6,
                   "min_margin": 0.2, "enabled": ["umi_in_header", "qiaseq_umi", "random_4n", "cats", "plain"],
                   "adapter_probes": ["TGGAATTCTCGG", "AGATCGGAAGAGC"], "detectors": {}}
REQUIRED_ATTRS = ("NAME", "DESCRIPTION", "DEFAULTS", "STRUCTURE", "detect")


class DetectionError(Exception):
    pass


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def available_detectors(directory=DETECTOR_DIR):
    """detectors/ 下每个不以 _ 开头的 .py 就是一个插件；NAME 必须等于文件名。"""
    found = {}
    for path in sorted(Path(directory).glob("*.py")):
        if path.name.startswith("_"):
            continue
        spec = importlib.util.spec_from_file_location(f"mirna_detector_{path.stem}", path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        missing = [a for a in REQUIRED_ATTRS if not hasattr(module, a)]
        if missing:
            raise DetectionError(f"检测器 {path.name} 缺少 {', '.join(missing)}")
        if module.NAME != path.stem:
            raise DetectionError(f"检测器 {path.name} 的 NAME={module.NAME!r} 必须与文件名一致")
        module.SOURCE_SHA256 = sha256(path)
        found[module.NAME] = module
    return found


def deep_merge(base, override):
    out = copy.deepcopy(base)
    for key, value in (override or {}).items():
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = deep_merge(out[key], value)
        else:
            out[key] = copy.deepcopy(value)
    return out


def open_text(path):
    with open(path, "rb") as probe:
        magic = probe.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path, "rt")


def sample_fastq(path, n, skip=0):
    """取文件开头（跳过 skip 条后）n 条 reads；校验 FASTQ 四行结构。"""
    headers, seqs = [], []
    with open_text(path) as handle:
        index = 0
        while len(seqs) < n:
            h = handle.readline()
            if not h:
                break
            s, plus, q = handle.readline(), handle.readline(), handle.readline()
            if not h.startswith("@") or not plus.startswith("+") or not q:
                raise DetectionError(f"{path} 第 {index * 4 + 1} 行附近不是合法 FASTQ 记录")
            if len(s.rstrip("\n")) != len(q.rstrip("\n")):
                raise DetectionError(f"{path} 第 {index + 1} 条 read 的序列与质量长度不一致")
            index += 1
            if index <= skip:
                continue
            headers.append(h[1:].rstrip("\n"))
            seqs.append(s.rstrip("\n").upper())
    return headers, seqs


def detection_settings(config):
    settings = deep_merge(GLOBAL_DEFAULTS, config.get("library_detection") or {})
    for key in ("sample_reads", "min_reads"):
        if not isinstance(settings[key], int) or settings[key] < 1:
            raise DetectionError(f"library_detection.{key} 必须是正整数")
    if not isinstance(settings["skip_reads"], int) or settings["skip_reads"] < 0:
        raise DetectionError("library_detection.skip_reads 必须是非负整数")
    if settings["min_reads"] > settings["sample_reads"]:
        raise DetectionError("library_detection.min_reads 不能大于 sample_reads")
    for key in ("min_score", "min_margin"):
        if not isinstance(settings[key], (int, float)) or not 0 <= settings[key] <= 1:
            raise DetectionError(f"library_detection.{key} 必须在 0–1 之间")
    if not isinstance(settings["enabled"], list) or not settings["enabled"]:
        raise DetectionError("library_detection.enabled 至少启用一个检测器")
    return settings


def detector_params(detectors, settings):
    """各检测器的最终参数 = 插件 DEFAULTS + config.yaml 覆盖；覆盖中的未知检测器/键名直接报错。"""
    overrides = settings["detectors"] or {}
    unknown = sorted(set(overrides) - set(detectors))
    if unknown:
        raise DetectionError(f"library_detection.detectors 中没有对应插件：{', '.join(unknown)}")
    params = {}
    for name, module in detectors.items():
        extra = sorted(set(overrides.get(name) or {}) - set(module.DEFAULTS) - {"min_score"})
        if extra:
            raise DetectionError(f"library_detection.detectors.{name} 不支持 {', '.join(extra)}"
                                 f"（可用：{', '.join(sorted(module.DEFAULTS))}, min_score）")
        params[name] = deep_merge(module.DEFAULTS, overrides.get(name) or {})
    return params


def evaluate_sample(name, fastq, headers, seqs, detectors, settings, declared_adapter=None):
    """对一个样本运行全部启用的检测器并给出该样本的判定（called / ambiguous / insufficient）。"""
    sample = ReadSample(name, headers, seqs, [declared_adapter] if valid_adapter(declared_adapter) else [],
                        settings["adapter_probes"])
    params = detector_params(detectors, settings)
    record = {"sample": name, "fastq": str(fastq), "reads_sampled": sample.n,
              "max_read_length": sample.max_len, "scores": {}, "evidence": {}, "detected_structure": {}}
    hits = {}
    for det_name in settings["enabled"]:
        result = detectors[det_name].detect(sample, params[det_name]) if sample.n else \
            {"score": 0.0, "evidence": {}, "structure": {}}
        score = float(result["score"])
        record["scores"][det_name] = round(score, 4)
        record["evidence"][det_name] = result.get("evidence", {})
        record["detected_structure"][det_name] = result.get("structure", {})
        if score >= float(params[det_name].get("min_score", settings["min_score"])):
            hits[det_name] = score
    superseded = {s for d in hits for s in getattr(detectors[d], "SUPERSEDES", ())}
    ranked = sorted(((d, s) for d, s in hits.items() if d not in superseded), key=lambda kv: (-kv[1], kv[0]))
    record["hits"] = [d for d, _ in sorted(hits.items(), key=lambda kv: -kv[1])]
    record["superseded"] = sorted(superseded & set(hits))
    record["call"], record["call_status"], record["reason"] = _call(sample.n, ranked, record["scores"], settings)
    return record


def _call(n_reads, ranked, scores, settings):
    if n_reads < settings["min_reads"]:
        return None, "insufficient", f"只抽到 {n_reads} 条 reads，少于 min_reads={settings['min_reads']}"
    if not ranked:
        best = max(scores.items(), key=lambda kv: kv[1])
        return None, "insufficient", f"没有检测器达到阈值（最高 {best[0]}={best[1]}，min_score={settings['min_score']}）"
    (top, top_score), rest = ranked[0], ranked[1:]
    if not rest:
        return top, "called", f"{top} 命中（{top_score:.3f}）"
    second, second_score = rest[0]
    if top_score - second_score >= settings["min_margin"]:
        return top, "called", f"{top} 命中（{top_score:.3f}），领先 {second} {top_score - second_score:.3f}"
    return None, "ambiguous", (f"{top}={top_score:.3f} 与 {second}={second_score:.3f} "
                               f"差距小于 min_margin={settings['min_margin']}")


def _agree(values):
    values = [json.dumps(v, sort_keys=True) for v in values]
    return len(set(values)) == 1


def build_structure(chosen, module, records, manual, manual_params, warnings, errors):
    structure = copy.deepcopy(module.STRUCTURE)
    per_sample = [r["detected_structure"].get(chosen, {}) for r in records]
    keys = sorted({k for s in per_sample for k in s})
    for key in keys:
        values = [s.get(key) for s in per_sample]
        if key == "umi":
            lengths = [(v or {}).get("length") for v in values]
            known = [x for x in lengths if x is not None]
            if known and _agree(known) and len(known) == len(lengths):
                structure["umi"]["length"] = known[0]
            elif known:
                message = f"各样本检测到的 UMI 长度不一致：{dict(zip([r['sample'] for r in records], lengths))}"
                (warnings if manual else errors).append(message)
            continue
        if _agree(values) and values[0] is not None:
            structure[key] = values[0]
        elif key in ("adapter_3p", "adapter_probe"):
            structure[key] = None
            warnings.append(f"各样本 {key} 不一致，02 将使用每个样本自己的值：" +
                            ", ".join(f"{r['sample']}={v}" for r, v in zip(records, values)))
        elif key == "adapter_trimmed":
            structure[key] = False
    if manual:
        for key, value in (manual_params or {}).items():
            if value is None:
                continue
            if key == "umi_length":
                structure["umi"]["length"] = int(value)
            elif key == "adapter_3p":
                if not re.fullmatch(r"[ACGTNacgtn]{8,}", str(value)):
                    raise DetectionError(f"library_structure_params.adapter_3p 不是有效序列：{value}")
                structure["adapter_3p"] = str(value).upper()
                structure.pop("adapter_probe", None)
            else:
                raise DetectionError(f"library_structure_params 不支持的键：{key}")
    elif any(v is not None for v in (manual_params or {}).values()):
        warnings.append("library_structure=auto，library_structure_params 中的值被忽略（只用于手动覆盖）")
    if structure["umi"]["present"] and not structure["umi"].get("length"):
        message = f"{chosen} 需要 UMI 长度，但检测和配置都没有给出"
        (warnings if manual else errors).append(message)
    structure.setdefault("adapter_trimmed", False)
    return structure


def decide(records, detectors, mode, manual_params):
    """全体样本 → 一个结论。返回 dict(library_structure, structure, status, reason, warnings, errors)。"""
    warnings, errors = [], []
    calls = {r["sample"]: r["call"] or r["call_status"] for r in records}
    manual = mode != "auto"
    if manual:
        if mode not in detectors:
            raise DetectionError(f"library_structure={mode!r} 不是已知类型；可用：auto, {', '.join(sorted(detectors))}")
        chosen = mode
        mismatched = {s: c for s, c in calls.items() if c != chosen}
        if mismatched:
            warnings.append(f"手动指定 {chosen}，但以下样本检测结论不同（未中断）：" +
                            ", ".join(f"{s}={c}" for s, c in mismatched.items()))
        status, reason = "manual_override", f"config.yaml 手动指定 library_structure={chosen}"
    else:
        errors.extend(f"样本 {r['sample']}：{r['call_status']}（{r['reason']}）"
                      for r in records if r["call_status"] != "called")
        types = sorted({r["call"] for r in records if r["call"]})
        if len(types) > 1:
            errors.append("样本间判定不一致：" + ", ".join(f"{s}={c}" for s, c in calls.items()))
        chosen = types[0] if types and not errors else None
        status, reason = "auto_consensus", f"全部 {len(records)} 个样本一致判定为 {chosen}"
    structure = build_structure(chosen, detectors[chosen], records, manual, manual_params, warnings, errors) \
        if chosen else None
    if errors:
        reason = ("自动判定失败：样本间结构参数不一致" if structure else
                  "自动判定失败；请核对证据，或在 config.yaml 手动指定 library_structure")
        chosen, structure, status = None, None, "failed"
    return {"library_structure": chosen, "structure": structure, "status": status, "reason": reason,
            "warnings": warnings, "errors": errors}


def sample_view(record, chosen, structure):
    detected = record["detected_structure"].get(chosen, {}) if chosen else {}
    view = {k: record[k] for k in ("sample", "fastq", "reads_sampled", "max_read_length",
                                   "call", "call_status", "reason", "hits", "superseded", "scores", "evidence")}
    if chosen:
        view["adapter_3p"] = structure.get("adapter_3p") or detected.get("adapter_3p")
        view["adapter_probe"] = structure.get("adapter_probe") or detected.get("adapter_probe")
        view["adapter_trimmed"] = bool(detected.get("adapter_trimmed", structure.get("adapter_trimmed", False)))
    return view


def write_json_atomic(path, data):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def write_summary(path, samples):
    with path.open("w", newline="", encoding="utf-8") as handle:
        names = sorted({d for s in samples for d in s["scores"]})
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", "reads_sampled", "call", "call_status", *[f"score_{d}" for d in names], "reason"])
        for s in samples:
            writer.writerow([s["sample"], s["reads_sampled"], s["call"] or "NA", s["call_status"],
                             *[s["scores"].get(d, "NA") for d in names], s["reason"]])


def run(samples, config, outdir, config_path=None, pipeline_version="2.2.0"):
    """samples: [{"sample","fastq","adapter_3p"}]。返回 (exit_code, result_dict)。"""
    settings = detection_settings(config)
    detectors = available_detectors()
    unknown = [d for d in settings["enabled"] if d not in detectors]
    if unknown:
        raise DetectionError(f"library_detection.enabled 中没有对应插件：{', '.join(unknown)}")
    params = detector_params(detectors, settings)
    mode = str(config.get("library_structure") or "auto")
    records = []
    for row in samples:
        headers, seqs = sample_fastq(row["fastq"], settings["sample_reads"], settings["skip_reads"])
        record = evaluate_sample(row["sample"], row["fastq"], headers, seqs, detectors, settings,
                                 row.get("adapter_3p"))
        records.append(record)
        print(f"[01b] {record['sample']}: {record['call_status']} {record['call'] or ''} "
              f"| {record['reason']} | " + " ".join(f"{k}={v}" for k, v in record["scores"].items()), flush=True)
    decision = decide(records, detectors, mode, config.get("library_structure_params") or {})
    chosen, structure = decision.pop("library_structure"), decision.pop("structure")
    result = {
        "schema_version": SCHEMA_VERSION,
        "module": MODULE,
        "pipeline_version": pipeline_version,
        "generated_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        "config_mode": mode,
        "library_structure": chosen,
        "manual_override": mode != "auto",
        "decision": decision,
        "structure": structure,
        "detection": {
            **{k: settings[k] for k in ("sample_reads", "skip_reads", "min_reads", "min_score", "min_margin",
                                        "adapter_probes")},
            "detectors": {name: {"enabled": name in settings["enabled"],
                                 "description": detectors[name].DESCRIPTION,
                                 "params": params[name],
                                 "supersedes": list(getattr(detectors[name], "SUPERSEDES", ())),
                                 "sha256": detectors[name].SOURCE_SHA256} for name in sorted(detectors)},
            "config_sha256": sha256(config_path) if config_path and Path(config_path).exists() else None,
        },
        "samples": [sample_view(r, chosen, structure or {}) for r in records],
    }
    return write_outputs(Path(outdir), result), result


def write_outputs(outdir, result):
    """成功：写 library_structure.json + complete.done；失败：删除旧结论，只写 failed.json。返回退出码。"""
    outdir.mkdir(parents=True, exist_ok=True)
    decision = result["decision"]
    final, failed = outdir / "library_structure.json", outdir / "library_structure.failed.json"
    write_summary(outdir / "library_structure_summary.tsv", result["samples"])
    from library_evidence import write_evidence
    write_evidence(outdir, result)
    for w in decision["warnings"]:
        print(f"[01b] 警告：{w}", flush=True)
    if decision["status"] == "failed":
        for stale in (final, outdir / "complete.done"):
            stale.unlink(missing_ok=True)
        write_json_atomic(failed, result)
        for e in decision["errors"]:
            print(f"[01b] 错误：{e}", file=sys.stderr, flush=True)
        print(f"[01b] 停止：{decision['reason']}。证据：{failed}；摘要：{outdir / 'library_structure_summary.tsv'}",
              file=sys.stderr, flush=True)
        return 3
    failed.unlink(missing_ok=True)
    write_json_atomic(final, result)
    (outdir / "complete.done").write_text(result["generated_at"] + "\n")
    print(f"[01b] 判定：{result['library_structure']}（{decision['status']}）；{decision['reason']}。输出：{final}",
          flush=True)
    return 0


def project_samples(root):
    rows = load_samples(root, require_fastq=True)
    return ([{"sample": r["sample"], "fastq": r["fastq"], "adapter_3p": r.get("adapter_3p")} for r in rows],
            module_outdir(project_settings(root), MODULE, root))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", type=Path, default=ROOT, help="工程根目录（默认本代码树）")
    parser.add_argument("--config", type=Path, help="默认 <root>/config/config.yaml")
    parser.add_argument("--sample", action="append", metavar="NAME=FASTQ",
                        help="不读样本表，直接指定样本（可重复；用于测试或单独检查）")
    parser.add_argument("--outdir", type=Path, help="默认 MIRNA_OUTDIR/01b_library_structure 或 modules/01b_library_structure/results")
    parser.add_argument("--report-json", type=Path, help="只把已有 JSON 转成证据表，不读取 FASTQ，不改变结论或状态；需 --outdir")
    args = parser.parse_args()
    try:
        if args.report_json:
            if args.outdir is None:
                raise DetectionError("--report-json 需要 --outdir")
            from library_evidence import write_evidence
            write_evidence(args.outdir, json.loads(args.report_json.read_text()))
            return
        config_path = args.config or args.root / "config/config.yaml"
        config = pipeline_config.load_checked(config_path)
        if args.sample:
            samples = []
            for item in args.sample:
                name, sep, path = item.partition("=")
                if not sep or not name or not Path(path).is_file():
                    raise DetectionError(f"--sample 需写成 NAME=/存在的/FASTQ：{item}")
                samples.append({"sample": name, "fastq": str(Path(path).resolve())})
            outdir = args.outdir
            if outdir is None:
                raise DetectionError("使用 --sample 时必须同时给出 --outdir")
        else:
            samples, default_out = project_samples(args.root.resolve())
            outdir = args.outdir or default_out
        version = str(pipeline_config.get(config, "pipeline.version", "2.2.0"))
        code, _ = run(samples, config, outdir, config_path, version)
        sys.exit(code)
    except (OSError, ValueError, KeyError, DetectionError) as error:
        sys.exit(f"01b 停止：{error}")


if __name__ == "__main__":
    main()
