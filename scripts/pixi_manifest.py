#!/usr/bin/env python3
"""由 envs/*.yml 生成 pixi.toml（环境定义只维护 envs/*.yml 一份；pixi 与 micromamba 共用）。

- 每个 YAML 生成同名 feature 与 environment（mirna-qc → pixi 环境 mirna-qc），因此两种后端的环境名完全相同，
  脚本里的 `mirna_env mirna-qc …` 不需要任何映射表；
- conda 写法转换：`pkg=1.2` → "1.2.*"（与 conda 的模糊匹配一致），`pkg>=1` 原样，`pkg` → "*"；
- 频道统一 conda-forge + bioconda、linux-64；只有 YAML 显式列出 defaults 的环境（mirna-mirador，服务器上以
  CONDA_CHANNEL_PRIORITY=flexible 创建，python 3.7.13 只在 defaults 有）追加 Anaconda main 并关闭严格频道优先级，
  与 scripts/env.sh 的 env_create 一致；
- 非 conda 软件（miRador 源码、psRobot、TAPIR、MiRNATarget、PAREsnip2、Rfam 索引）不进 pixi.toml 依赖，
  以 pixi tasks 调用 setup.sh 与核验脚本（见 TASKS）。

用法：
  python3 scripts/pixi_manifest.py           # 写 pixi.toml
  python3 scripts/pixi_manifest.py --check   # 与 envs/*.yml 不一致时退出码 1（tests 调用）
"""
import argparse
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
CHANNELS = ("conda-forge", "bioconda")
ANACONDA_MAIN = "https://repo.anaconda.com/pkgs/main"   # YAML 中的 defaults
# pixi tasks（默认环境中运行；脚本内部经 mirna_env 进入各自环境）
TASKS = {
    "setup": "bash setup.sh --existing",     # pixi install --frozen 之后补齐各模块的非 conda 软件并核验
    "verify": "bash scripts/verify_envs.sh",
}


def read_env_yaml(path):
    """只读本仓库 envs/*.yml 用到的写法：name / channels / dependencies 列表与 # 注释。"""
    name, deps, channels, section = None, [], [], None
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.split("#", 1)[0].rstrip()
        if not line:
            continue
        if not line.startswith(" "):
            key, _, value = line.partition(":")
            section = key.strip()
            if section == "name":
                name = value.strip()
            continue
        item = line.strip()
        if item.startswith("- "):
            (deps if section == "dependencies" else channels if section == "channels" else []).append(item[2:].strip())
    if not name or not deps:
        raise ValueError(f"{path} 缺少 name 或 dependencies")
    return name, deps, "defaults" in channels


def to_spec(dep):
    match = re.fullmatch(r"([A-Za-z0-9_.\-]+)\s*(>=|<=|==|=|>|<)?\s*(\S*)", dep)
    if not match:
        raise ValueError(f"无法转换依赖：{dep}")
    pkg, op, version = match.groups()
    if not op:
        return pkg, "*"
    if op == "=":
        return pkg, version if version.endswith("*") else f"{version}.*"
    return pkg, f"{op}{version}"


def environments(env_dir=ROOT / "envs"):
    """[(yml 文件名, 环境名, 是否用 defaults, [(包, 版本)])]，按文件名排序。"""
    out = []
    for path in sorted(env_dir.glob("*.yml")):
        name, deps, defaults = read_env_yaml(path)
        out.append((path.name, name, defaults, [to_spec(d) for d in deps]))
    return out


def render(envs):
    q = '"{}"'.format
    lines = ["# 由 scripts/pixi_manifest.py 根据 envs/*.yml 生成，请勿手改；改依赖请改 envs/*.yml 后重新生成并 pixi lock。",
             "[workspace]", 'name = "plant-mirna"', 'version = "2.2.0"',
             f"channels = [{', '.join(map(q, CHANNELS))}]", 'platforms = ["linux-64"]', "",
             "[activation.env]", 'MIRNA_ENV_BACKEND = "pixi"', "",
             "[tasks]"]
    lines += [f"{k} = {q(v)}" for k, v in TASKS.items()]
    lines.append("")
    for yml, name, defaults, deps in envs:
        if defaults:
            lines += [f"# envs/{yml} 列出 defaults：对应 conda 的 flexible 频道优先级", f"[feature.{name}]",
                      f"channels = [{', '.join(map(q, (*CHANNELS, ANACONDA_MAIN)))}]", 'channel-priority = "disabled"', ""]
        lines += [f"# envs/{yml}", f"[feature.{name}.dependencies]"]
        lines += [f"{pkg} = {q(spec)}" for pkg, spec in deps]
        lines.append("")
    lines.append("[environments]")
    lines += [f'{name} = {{ features = ["{name}"], no-default-feature = true }}' for _, name, _, _ in envs]
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    text, target = render(environments()), ROOT / "pixi.toml"
    if args.check:
        if not target.exists() or target.read_text(encoding="utf-8") != text:
            sys.exit("pixi.toml 与 envs/*.yml 不一致：请运行 python3 scripts/pixi_manifest.py 并重新 pixi lock")
        print("pixi.toml 与 envs/*.yml 一致")
        return
    target.write_text(text, encoding="utf-8")
    print(f"已写 {target}")


if __name__ == "__main__":
    main()
