#!/usr/bin/env python3
"""统一读取当前工程配置、样本和比较表；只读，不安装软件、不创建结果。"""
import argparse
import csv
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
SAFE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*\Z")


def settings(root=ROOT):
    """让 Bash 解析受用户管理的 .env；不自行猜测旧工程位置。

    工程默认来自 project.sh（config.sh + project.env）。显式运行覆盖
    （MIRNA_RUN_THREADS、MIRNA_RUN_MEMORY_GB、MIRNA_RUN_CONTRACT）会放行给
    子进程并由 scripts/run_config.apply_run_overlay 再应用一次，保证 Python
    子进程不会悄悄回到 project.env 的默认线程/内存。未设置运行覆盖时行为与原来相同。
    """
    root = Path(root).resolve()
    passthrough = {"MIRNA_RUN_THREADS", "MIRNA_RUN_MEMORY_GB", "MIRNA_RUN_CONTRACT"}
    env = {k: v for k, v in os.environ.items()
           if (not k.startswith("MIRNA_")) or k in passthrough}
    result = subprocess.run(["bash", "-c", 'source "$1" || exit; env -0',
                             "bash", str(root / "scripts/project.sh")],
                            capture_output=True, env=env)
    if result.returncode:
        raise ValueError(result.stderr.decode().strip() or "无法读取工程配置")
    config = {k: v for item in result.stdout.decode().split("\0") if "=" in item
              for k, v in [item.split("=", 1)] if k.startswith("MIRNA_")}
    scripts_dir = Path(__file__).resolve().parent
    if str(scripts_dir) not in sys.path:
        sys.path.insert(0, str(scripts_dir))
    from run_config import apply_run_overlay
    return apply_run_overlay(config, os.environ)


def read_rows(path, fields):
    with Path(path).open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = reader.fieldnames or []
        if len(header) != len(set(header)) or not set(fields) <= set(header):
            raise ValueError(f"表头缺列或重复：{path}；需要 {', '.join(fields)}")
        rows = list(reader)
    if not rows or any(None in r or any(v is None for v in r.values()) for r in rows):
        raise ValueError(f"表为空或列数不一致：{path}")
    if any(any(c in value for c in "\t\r\n") for row in rows for value in row.values()):
        raise ValueError(f"字段不能含制表符或换行：{path}")
    return rows


def library_code(index):
    """旧软件的三字符文库码按样本表顺序生成，不从样本名称截取。"""
    digits = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    if not 0 <= index < 26 * 36 * 36:
        raise ValueError("样本数超过三字符文库码容量")
    return chr(65 + index // 1296) + digits[index // 36 % 36] + digits[index % 36]


def load_samples(root=ROOT, require_fastq=False):
    root = Path(root).resolve()
    config = settings(root)
    rows = read_rows(root / "config/samples.tsv", ("sample", "group", "replicate", "fastq"))
    seen, paths, replicates = set(), set(), set()
    for index, row in enumerate(rows):
        for field in ("sample", "group"):
            if not SAFE_ID.fullmatch(row[field]):
                raise ValueError(f"{field} 仅用字母、数字、下划线、点或短横线：{row[field]}")
        key = (row["group"], row["replicate"])
        if not row["replicate"] or key in replicates or row["sample"] in seen:
            raise ValueError(f"样本名或组内生物重复标记重复/为空：{row['sample']}")
        if not row["fastq"]:
            raise ValueError(f"FASTQ 路径为空：{row['sample']}")
        path = Path(row["fastq"])
        if not path.is_absolute():
            base = Path(config.get("MIRNA_RAW_DIR", ""))
            if not base.is_absolute():
                raise ValueError("FASTQ 使用相对文件名时，MIRNA_RAW_DIR 必须为绝对路径")
            path = base / path
        path = path.resolve()
        if path in paths:
            raise ValueError(f"同一个 FASTQ 不能登记为两个独立生物样本：{path}")
        if require_fastq and (not path.is_file() or not path.stat().st_size):
            raise ValueError(f"FASTQ 缺失或为空：{path}")
        row.update(fastq=str(path), code=library_code(index),
                   clean_fastq=str(root / "modules/02_trim_clean/results" / f"{row['sample']}_trimmed.fq.gz"))
        for field in ("adapter_3p", "umi", "batch"):
            row.setdefault(field, "UNKNOWN")
        seen.add(row["sample"])
        paths.add(path)
        replicates.add(key)
    return rows


def module_outdir(config, module, root=ROOT):
    """模块结果目录的唯一解析规则：设了 MIRNA_OUTDIR 写 $MIRNA_OUTDIR/<模块>，否则沿用 modules/<模块>/results。

    v2.2.0 已迁移 01b、01c；其余模块迁移时只需改为调用本函数（见 MODULE_INTERFACE.md）。
    """
    value = (config.get("MIRNA_OUTDIR") or "").strip()
    if not value:
        return Path(root).resolve() / "modules" / module / "results"
    if not Path(value).is_absolute():
        raise ValueError(f"MIRNA_OUTDIR 必须是绝对路径：{value}")
    return Path(value) / module


BACKENDS = ("pixi", "micromamba", "direct")


def pixi_paths():
    """与 mirna_env.sh 的 _mirna_pixi_paths 相同：工作区、清单、pixi 程序、状态根（全部在工作流目录内）。"""
    manifest = Path(os.environ.get("MIRNA_PIXI_MANIFEST", ROOT / "pixi.toml"))
    ws = manifest.parent
    root = Path(os.environ.get("MIRNA_PIXI_ROOT", ws / "tools/pixi"))
    return ws, manifest, Path(os.environ.get("MIRNA_PIXI", root / "bin/pixi")), root


def tool_cmd(env, *args):
    """与 scripts/mirna_env.sh 的 mirna_env 一致：MIRNA_ENV_BACKEND=pixi（默认）|micromamba|direct。
    pixi 只运行不安装（--no-install）；环境缺失时立即退出并提示在登录节点运行 setup.sh。"""
    argv = [str(a) for a in args]
    backend = os.environ.get("MIRNA_ENV_BACKEND", "pixi")
    if backend == "pixi":
        ws, manifest, pixi, root = pixi_paths()
        if not os.access(pixi, os.X_OK):
            raise SystemExit(f"ERROR: 未找到工作流内的 pixi：{pixi}。请在登录节点运行 bash {ws}/setup.sh。")
        meta = ws / ".pixi/envs" / env / "conda-meta"
        if not meta.is_dir():
            raise SystemExit(f"ERROR: pixi 环境 {env} 未安装（{ws}/.pixi/envs/{env}）。分析步骤不会自动安装；"
                             f"请在可联网的登录节点运行 bash {ws}/setup.sh。")
        recorded = (meta / "pixi_env_prefix").read_text().strip() if (meta / "pixi_env_prefix").is_file() else ""
        if recorded and not recorded.startswith(f"{ws}/.pixi/envs/{env}"):
            raise SystemExit(f"ERROR: 工作流目录已移动（环境装于 {recorded.removesuffix('/conda-meta')}）。请在登录节点运行 "
                             f"bash {ws}/setup.sh --rebuild，从目录内缓存离线重建环境。")
        return ["env", f"PIXI_HOME={root}/home", f"PIXI_CACHE_DIR={root}/cache",
                f"PIXI_CONFIG_FILE={ws}/tools/pixi/config.toml", str(pixi),
                "run", "--frozen", "--no-install", "--manifest-path", str(manifest), "-e", env, "-x", *argv]
    if backend == "micromamba":
        return ["micromamba", "run", "-n", env, *argv]
    if backend == "direct":
        return argv
    raise SystemExit(f"未知 MIRNA_ENV_BACKEND={backend}（可选 {'|'.join(BACKENDS)}）")


def load_comparisons(root=ROOT):
    groups = {s["group"] for s in load_samples(root)}
    rows = read_rows(Path(root) / "config/comparisons.tsv", ("comparison", "numerator", "denominator"))
    seen = set()
    for row in rows:
        name, a, b = (row[f] for f in ("comparison", "numerator", "denominator"))
        if not SAFE_ID.fullmatch(name) or name in seen or a == b or a not in groups or b not in groups:
            raise ValueError(f"比较名称重复/非法或分组不存在：{row}")
        seen.add(name)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("samples", "comparisons", "settings", "outdir"))
    parser.add_argument("module", nargs="?", help="outdir 命令的模块名，如 01b_library_structure")
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--field")
    parser.add_argument("--format", choices=("tsv",), default="tsv")
    parser.add_argument("--require-fastq", action="store_true")
    args = parser.parse_args()
    try:
        if args.command == "outdir":
            if not args.module or not SAFE_ID.fullmatch(args.module):
                parser.error("outdir 需要模块名")
            print(module_outdir(settings(args.root), args.module, args.root))
            return
        if args.command == "settings":
            rows = [dict(key=k, value=v) for k, v in sorted(settings(args.root).items())]
            fields = ("key", "value")
        elif args.command == "samples":
            rows = load_samples(args.root, args.require_fastq)
            fields = ("sample", "group", "replicate", "fastq", "clean_fastq", "code")
        else:
            rows = load_comparisons(args.root)
            fields = ("comparison", "numerator", "denominator")
        if args.field:
            for row in rows:
                print(row[args.field])
        else:
            writer = csv.DictWriter(sys.stdout, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"工程配置错误：{error}\n")


if __name__ == "__main__":
    main()
