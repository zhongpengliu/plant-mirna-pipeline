#!/usr/bin/env python3
"""建库结构的共享词汇表 + 读取 01b 标准输出 library_structure.json 的唯一入口（只读）。

- 类型、UMI 类型、MIRNA_TRIM_MODE 取值、接头有效性只在这里定义，01b / 02 / 配置检查共用；
- 校验 schema_version、模块名和判定状态；
- 校验 json 中的样本与当前 samples.tsv 一致（样本名与 FASTQ 绝对路径），不一致即要求重跑 01b；
- 提供按样本取接头、残留检查探针等便捷函数。

命令行：
  python3 scripts/library_structure.py check
  python3 scripts/library_structure.py get library_structure
  python3 scripts/library_structure.py get structure.umi.length
  python3 scripts/library_structure.py probe --sample S1     # 02_check 的接头残留探针
  python3 scripts/library_structure.py path
"""
import argparse
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from project import load_samples, module_outdir, settings  # noqa: E402

MODULE = "01b_library_structure"
SUPPORTED_SCHEMA = {"1.0"}
# 与 modules/01b_library_structure/lib/detectors/<name>.py 一一对应（tests 校验二者一致）
TYPES = ("plain", "umi_in_header", "qiaseq_umi", "random_4n", "cats")
UMI_TYPES = frozenset({"umi_in_header", "qiaseq_umi"})
TRIM_MODES = ("small_rna", "explicit", "library_structure")
_ADAPTER = re.compile(r"[ACGTNacgtn]{8,}")


def valid_adapter(seq):
    """3′ 接头必须是至少 8 nt 的 ACGTN 序列；UNKNOWN/NA/空等占位符一律无效，不回退。"""
    return bool(seq) and bool(_ADAPTER.fullmatch(str(seq).strip()))


def trim_mode(config):
    """读取并校验 project.env 的 MIRNA_TRIM_MODE（区分大小写）。"""
    mode = (config.get("MIRNA_TRIM_MODE") or "").strip()
    if mode not in TRIM_MODES:
        raise ValueError(f"MIRNA_TRIM_MODE={config.get('MIRNA_TRIM_MODE')!r} 无效；只允许 {' / '.join(TRIM_MODES)}（区分大小写）")
    return mode


class LibraryStructureError(ValueError):
    pass


def json_path(root=ROOT, config=None):
    config = settings(root) if config is None else config
    return module_outdir(config, MODULE, root) / "library_structure.json"


def load(root=ROOT, rows=None, path=None):
    """读取并校验 library_structure.json；rows 为 load_samples 的结果（缺省时自动读取）。"""
    root = Path(root).resolve()
    path = Path(path) if path else json_path(root)
    if not path.is_file():
        failed = path.with_name("library_structure.failed.json")
        hint = f"；上次 01b 判定失败，证据见 {failed}" if failed.exists() else ""
        raise LibraryStructureError(
            f"缺少 {path}：请先运行 01b（bash run_pipeline.sh --from 01b --to 01b 或 "
            f"bash modules/01b_library_structure/run.slurm）{hint}")
    data = json.loads(path.read_text(encoding="utf-8"))
    if data.get("schema_version") not in SUPPORTED_SCHEMA or data.get("module") != MODULE:
        raise LibraryStructureError(f"{path} 不是受支持的 01b 输出（schema_version={data.get('schema_version')}）")
    if data.get("decision", {}).get("status") not in ("auto_consensus", "manual_override"):
        raise LibraryStructureError(f"{path} 的判定状态不可用：{data.get('decision', {}).get('status')}")
    if data.get("library_structure") not in TYPES or not data.get("structure"):
        raise LibraryStructureError(f"{path} 缺少判定类型或结构参数")
    rows = load_samples(root, require_fastq=False) if rows is None else rows
    current = {r["sample"]: str(Path(r["fastq"]).resolve()) for r in rows}
    recorded = {s["sample"]: str(Path(s["fastq"]).resolve()) for s in data.get("samples", [])}
    if current != recorded:
        missing = sorted(set(current) - set(recorded))
        extra = sorted(set(recorded) - set(current))
        changed = sorted(s for s in set(current) & set(recorded) if current[s] != recorded[s])
        raise LibraryStructureError(
            f"{path} 与当前 samples.tsv 不一致（缺少 {missing}，多出 {extra}，路径变化 {changed}）；请重跑 01b")
    data["_path"] = str(path)
    return data


def sample_entry(data, sample):
    for entry in data["samples"]:
        if entry["sample"] == sample:
            return entry
    raise LibraryStructureError(f"library_structure.json 中没有样本 {sample}")


def sample_adapter(data, sample):
    entry = sample_entry(data, sample)
    return entry.get("adapter_3p") or data["structure"].get("adapter_3p")


def trim_adapter(data, sample):
    """02 要切除的 3′ 接头：CATS 为 polyA 之后的接头，其余为样本（或全体）检测到的接头。"""
    if data["library_structure"] == "cats":
        return data["structure"]["adapter_after_polya"]
    return sample_adapter(data, sample)


def residual_probe(data, sample):
    """去接头后检查接头残留时用的 12 nt 探针。"""
    return (trim_adapter(data, sample) or "")[:12]


def _get(data, dotted):
    node = data
    for part in dotted.split("."):
        if not isinstance(node, dict) or part not in node:
            raise KeyError(dotted)
        node = node[part]
    return node


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=("check", "get", "probe", "path"))
    parser.add_argument("key", nargs="?")
    parser.add_argument("--sample")
    parser.add_argument("--root", type=Path, default=ROOT)
    args = parser.parse_args()
    try:
        if args.command == "path":
            print(json_path(args.root))
            return
        data = load(args.root)
        if args.command == "check":
            print(f"library_structure={data['library_structure']}（{data['decision']['status']}）；{data['_path']}")
        elif args.command == "get":
            value = _get(data, args.key or "library_structure")
            print(json.dumps(value, ensure_ascii=False) if isinstance(value, (dict, list, bool)) or value is None
                  else value)
        else:
            if not args.sample:
                parser.error("probe 需要 --sample")
            print(residual_probe(data, args.sample))
    except (OSError, ValueError, KeyError) as error:
        sys.exit(f"library_structure.json 读取失败：{error}")


if __name__ == "__main__":
    main()
