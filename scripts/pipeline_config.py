#!/usr/bin/env python3
"""读取 config/config.yaml 的受限 YAML 子集（v2.2.0 起集中管理流程开关）。

mirna-core 环境不带 PyYAML，因此这里只支持本流程需要的写法：
- 两空格缩进的嵌套映射 `key: value` / `key:`；
- 标量：整数、小数、true/false、null/~、带或不带引号的字符串；
- 行内列表 `[a, b, 3]`；
- `#` 之后为注释（引号内的 # 保留）。
不支持多行字符串、锚点、`- item` 块列表；遇到即报错，不静默忽略。

命令行：
  python3 scripts/pipeline_config.py get library_structure
  python3 scripts/pipeline_config.py get library_detection.sample_reads --default 300000
  python3 scripts/pipeline_config.py dump
  python3 scripts/pipeline_config.py check     # 校验取值；[planned] 开关被打开时报错
"""
import argparse
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = ROOT / "config/config.yaml"
_KEY = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]*\Z")


def _strip_comment(line):
    out, quote = [], None
    for i, ch in enumerate(line):
        if quote:
            if ch == quote:
                quote = None
        elif ch in "'\"":
            quote = ch
        elif ch == "#" and (i == 0 or line[i - 1].isspace()):
            break
        out.append(ch)
    return "".join(out).rstrip()


def parse_scalar(text):
    text = text.strip()
    if text == "":
        return None
    if text[0] in "'\"":
        if len(text) < 2 or text[-1] != text[0]:
            raise ValueError(f"引号未闭合：{text}")
        return text[1:-1]
    if text.startswith("["):
        if not text.endswith("]"):
            raise ValueError(f"行内列表未闭合：{text}")
        body = text[1:-1].strip()
        return [] if not body else [parse_scalar(x) for x in body.split(",")]
    low = text.lower()
    if low in ("true", "yes", "on"):
        return True
    if low in ("false", "no", "off"):
        return False
    if low in ("null", "~", "none"):
        return None
    if re.fullmatch(r"[+-]?[0-9]+", text):
        return int(text)
    if re.fullmatch(r"[+-]?([0-9]+\.[0-9]*|\.[0-9]+)([eE][+-]?[0-9]+)?", text):
        return float(text)
    return text


def load_config(path=DEFAULT_CONFIG):
    path = Path(path)
    if not path.exists():
        return {}
    root = {}
    stack = [(-1, root)]  # (indent, mapping)
    for line_no, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if "\t" in raw[: len(raw) - len(raw.lstrip())]:
            raise ValueError(f"{path}:{line_no} 缩进不能用制表符")
        line = _strip_comment(raw)
        if not line.strip():
            continue
        indent = len(line) - len(line.lstrip(" "))
        if indent % 2:
            raise ValueError(f"{path}:{line_no} 缩进须为两个空格的倍数")
        body = line.strip()
        if body.startswith("- "):
            raise ValueError(f"{path}:{line_no} 不支持块列表，请写成行内列表 [a, b]")
        if ":" not in body:
            raise ValueError(f"{path}:{line_no} 无法解析：{body}")
        key, _, value = body.partition(":")
        key = key.strip()
        if not _KEY.fullmatch(key):
            raise ValueError(f"{path}:{line_no} 键名非法：{key}")
        while stack and indent <= stack[-1][0]:
            stack.pop()
        parent = stack[-1][1]
        if indent > stack[-1][0] + 2 and stack[-1][0] >= 0:
            raise ValueError(f"{path}:{line_no} 缩进跳级")
        if key in parent:
            raise ValueError(f"{path}:{line_no} 重复的键：{key}")
        if value.strip() == "":
            parent[key] = {}
            stack.append((indent, parent[key]))
        else:
            parent[key] = parse_scalar(value)
    return root


_MISSING = object()


def get(config, dotted, default=_MISSING):
    node = config
    for part in dotted.split("."):
        if not isinstance(node, dict) or part not in node:
            if default is _MISSING:
                raise KeyError(f"config.yaml 缺少配置项：{dotted}")
            return default
        node = node[part]
    return node


sys.path.insert(0, str(ROOT / "scripts"))
from library_structure import TYPES  # noqa: E402

LIBRARY_TYPES = ("auto", *TYPES)
# 04 逐库资源段（v2.1.x 格式不变）：段名 → 允许的正整数字段；第一个字段为并行库数（sRNAminer 除外）
DISCOVERY_RESOURCES = {
    "ShortStack": ("prepare_parallel_libraries",),
    "miRador": ("parallel_libraries", "bowtie_threads_per_library"),
    "miRDeep-P2": ("parallel_libraries", "threads_per_library"),
    "sRNAminer": ("threads", "parallel_libraries"),
}
# 允许的顶层段落及其子键（None = 标量或由专门函数校验）；拼错的键直接报错，不静默按默认值运行。
SCHEMA = {
    **{name: None for name in DISCOVERY_RESOURCES},
    "pipeline": {"version", "outdir_migration"},
    "library_structure": None,
    "library_structure_params": {"adapter_3p", "umi_length"},
    "library_detection": {"sample_reads", "skip_reads", "min_reads", "min_score", "min_margin", "enabled",
                          "adapter_probes", "detectors"},
    "umi": {"dedup", "qiaseq_adapter_mismatches"},
    "mirtrace": {"enabled", "species", "expected_clade", "heap_mb", "custom_db_folder"},
    "contamination": {"method", "bowtie_mismatches", "categories"},
    "references_registry": {"enabled"},
    "homology": {"databases", "pmiren"},
    "degradome": {"skip_if_missing"},
}
UMI_DEDUP_MODES = ("exact_sequence_umi", "none")
# miRTrace 1.0.1 的 14 个类群（trace / qc 的 contamination 报告；expected_clade 只能取其一）
MIRTRACE_CLADES = ("bryophytes", "lycopods", "gymnosperms", "monocots", "dicots", "sponges", "nematode", "insects",
                   "lophotrochozoa", "echinoderms", "fish", "birds_reptiles", "rodents", "primates")
# [planned] 开关：值不等于 "未启用" 时说明用户想用尚未实现的功能，入口直接停止，不静默忽略。
PLANNED_SWITCHES = {
    "contamination.method": ("exact_rfam", "03b 允许错配的 Bowtie 分类过滤"),
    "references_registry.enabled": (False, "参考库注册表"),
    "degradome.skip_if_missing": (False, "10 无降解组时跳过"),
}


def _positive_int(value, minimum=1):
    return isinstance(value, int) and not isinstance(value, bool) and value >= minimum


def umi_settings(config):
    """02 UMI 分支参数（已校验）。"""
    dedup = get(config, "umi.dedup", "exact_sequence_umi")
    mismatches = get(config, "umi.qiaseq_adapter_mismatches", 2)
    if dedup not in UMI_DEDUP_MODES:
        raise ValueError(f"umi.dedup={dedup!r} 无效；只允许 {' / '.join(UMI_DEDUP_MODES)}")
    if not _positive_int(mismatches, 0) or mismatches > 5:
        raise ValueError(f"umi.qiaseq_adapter_mismatches={mismatches!r} 必须是 0–5 的整数")
    return {"dedup": dedup, "qiaseq_adapter_mismatches": mismatches}


def mirtrace_settings(config):
    """01c miRTrace 参数（已校验）。species 是否在 miRTrace 自带库中由 01c 运行时用 --list-species 核对。"""
    m = get(config, "mirtrace", {}) or {}
    s = {"enabled": m.get("enabled", True), "species": m.get("species"), "expected_clade": m.get("expected_clade"),
         "heap_mb": m.get("heap_mb", 16000), "custom_db_folder": m.get("custom_db_folder")}
    if not isinstance(s["enabled"], bool):
        raise ValueError(f"mirtrace.enabled={s['enabled']!r} 必须是 true / false")
    if not _positive_int(s["heap_mb"], 1000):
        raise ValueError(f"mirtrace.heap_mb={s['heap_mb']!r} 必须是 ≥1000 的整数（MB）")
    if s["expected_clade"] not in (None, *MIRTRACE_CLADES):
        raise ValueError(f"mirtrace.expected_clade={s['expected_clade']!r} 无效；可选 {' / '.join(MIRTRACE_CLADES)} 或 null")
    if s["custom_db_folder"] is not None and not str(s["custom_db_folder"]).startswith("/"):
        raise ValueError(f"mirtrace.custom_db_folder={s['custom_db_folder']!r} 必须是绝对路径或 null")
    if s["enabled"] and not (isinstance(s["species"], str) and re.fullmatch(r"[a-z][a-z0-9_]*", s["species"])):
        raise ValueError(f"mirtrace.species={s['species']!r}：须填 miRTrace 物种代码（如 osa、ath、meta_species_all）")
    return s


HOMOLOGY_DATABASES = ("mirbase", "pmiren")
PMIREN_KEYS = {"version", "species", "exclude", "prefer"}


def homology_settings(config):
    """06b / 09 已知 miRNA 参考库选择（已校验）。PmiREN 版本须在 scripts/mirna_reference.py 的发布表中。"""
    databases = get(config, "homology.databases", list(HOMOLOGY_DATABASES))
    pm = get(config, "homology.pmiren", {}) or {}
    if not isinstance(databases, list) or not databases or len(set(databases)) != len(databases) \
            or set(databases) - set(HOMOLOGY_DATABASES):
        raise ValueError(f"homology.databases={databases!r} 须为 {list(HOMOLOGY_DATABASES)} 的非空子集（行内列表）")
    if not isinstance(pm, dict) or set(pm) - PMIREN_KEYS:
        raise ValueError(f"homology.pmiren 只能包含 {', '.join(sorted(PMIREN_KEYS))}")
    s = {"databases": databases, "pmiren_version": str(pm.get("version", "3.1")),
         "pmiren_species": pm.get("species", "all"), "pmiren_exclude": pm.get("exclude") or [],
         "pmiren_prefer": pm.get("prefer") or []}
    if s["pmiren_species"] != "all" and not (isinstance(s["pmiren_species"], list) and s["pmiren_species"]):
        raise ValueError("homology.pmiren.species 须为 all 或 PmiREN 物种目录名的行内列表（如 [Asparagus_officinalis]）")
    for key in ("pmiren_exclude", "pmiren_prefer"):
        if not isinstance(s[key], list):
            raise ValueError(f"homology.pmiren.{key[7:]} 须为行内列表")
    return s


def discovery_resources(config, require=True):
    """04 逐库资源段（ShortStack / miRador / miRDeep-P2 / sRNAminer）；与 v2.1.12 的校验规则相同。
    require=False 供总入口检查：只校验已写的段，"至少一段" 由 04 自己要求。"""
    sections = {k: v for k, v in config.items() if k in DISCOVERY_RESOURCES}
    if not sections and require:
        raise ValueError("config.yaml 至少要有一个软件配置段（ShortStack / miRador / miRDeep-P2 / sRNAminer）")
    for name, values in sections.items():
        fields = DISCOVERY_RESOURCES[name]
        if not isinstance(values, dict) or set(values) - set(fields) or \
                not all(_positive_int(v) for v in values.values()):
            raise ValueError(f"config.yaml 的 {name} 只能包含正整数字段 {', '.join(fields)}：{values}")
        required = ("threads",) if name == "sRNAminer" else fields
        if any(field not in values for field in required):
            raise ValueError(f"config.yaml 的 {name} 须填写 {', '.join(required)}")
    return sections


def check(config):
    """入口启动前的配置检查（结构、取值、[planned] 开关）；返回错误列表。"""
    errors = []
    for key, value in config.items():
        if key not in SCHEMA:
            errors.append(f"未知的顶层配置段 {key!r}（拼写错误？可用：{', '.join(SCHEMA)}）")
        elif SCHEMA[key] is not None:
            if not isinstance(value, dict):
                errors.append(f"{key} 应为映射（下一行两空格缩进写子键）")
            else:
                errors.extend(f"{key}.{sub} 不是已知配置项（可用：{', '.join(sorted(SCHEMA[key]))}）"
                              for sub in value if sub not in SCHEMA[key])
    mode = get(config, "library_structure", "auto")
    if mode not in LIBRARY_TYPES:
        errors.append(f"library_structure={mode!r} 无效；可选 {', '.join(LIBRARY_TYPES)}")
    for validate in (umi_settings, mirtrace_settings, homology_settings, lambda c: discovery_resources(c, require=False)):
        try:
            validate(config)
        except ValueError as error:
            errors.append(str(error))
    for key, (inactive, label) in PLANNED_SWITCHES.items():
        value = get(config, key, inactive)
        if value != inactive:
            errors.append(f"{key}={value!r}：{label} 是 [planned] 功能，v2.2.0 尚未实现；请保持 {inactive!r}")
    return errors


def load_checked(path=DEFAULT_CONFIG):
    """读取并完整校验；任何错误都抛 ValueError。各模块独立运行时也走同一套检查。"""
    config = load_config(path)
    errors = check(config) if config else []
    if errors:
        raise ValueError(f"{path} 配置错误：" + "；".join(errors))
    return config


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=("get", "dump", "check"))
    parser.add_argument("key", nargs="?")
    parser.add_argument("--default")
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    args = parser.parse_args()
    try:
        config = load_config(args.config)
        if args.command == "check":
            errors = check(config)
            for e in errors:
                print(f"配置错误：{e}", file=sys.stderr)
            if errors:
                sys.exit(2)
            print(f"config.yaml 检查通过：library_structure={get(config, 'library_structure', 'auto')}")
            return
        if args.command == "dump":
            print(json.dumps(config, ensure_ascii=False, indent=2))
            return
        if not args.key:
            parser.error("get 需要键名")
        value = get(config, args.key) if args.default is None else get(config, args.key, args.default)
        if isinstance(value, bool):
            print("true" if value else "false")
        elif isinstance(value, (dict, list)):
            print(json.dumps(value, ensure_ascii=False))
        elif value is None:
            print("")
        else:
            print(value)
    except (OSError, ValueError, KeyError) as error:
        sys.exit(f"配置错误：{error}")


if __name__ == "__main__":
    main()
