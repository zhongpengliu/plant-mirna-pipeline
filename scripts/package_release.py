#!/usr/bin/env python3
"""打包干净完整工程与既有分模块交付；逐文件核对，不携带运行配置或结果。"""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import tarfile
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
WORKSPACE = ROOT.parent
PREFIX = "Ophiopogon_miRNA_v2"
OMIT_DIRS = {".git", ".pixi", "__pycache__", ".pytest_cache", ".mypy_cache", "legacy", "tests",
             "logs", "work", "state", "node_modules", "alignments", "results", "archive"}
PIXI_STATE = {ROOT / "tools/pixi" / d for d in ("bin", "home", "cache")}   # 下载的 pixi 与缓存
CONFIGS = {"config/project.env", "config/samples.tsv", "config/comparisons.tsv", "config/degradome_samples.tsv"}
# 每个包都带共享环境定义与安装代码：模块 setup.sh 从根目录 pixi.toml/pixi.lock 只装本模块的环境。
COMMON = ("scripts", "config", "GUIDE.html", "DELIVERY.md", "pixi.toml", "pixi.lock", "envs", "tools/pixi/config.toml")
DISCOVERY = ("modules/04_discovery/lib/discovery.py", "modules/04_discovery/lib/discovery.sh")
# 安装包：根 setup.sh 依次运行各模块 setup.sh，模块的非 conda 软件安装脚本在其 lib/
SETUPS = tuple(f"modules/{p.parent.name}/{f}" for p in sorted((ROOT / "modules").glob("[0-9]*/setup.sh"))
               for f in ("setup.sh", "config.sh", "lib") if (p.parent / f).exists())
INSTALL = ("software", "setup.sh", "reset_micromamba_envs.sh", "README.md", "START_PEPLINE.md",
           "SERVER_RUN_COMMANDS.md", "modules/04_discovery/mirdp2/inputs", *SETUPS)
ZIP_SCOPES = {
    "modules/04_discovery/mirador/04B_miRador_scripts.zip": ("modules/04_discovery/mirador", *DISCOVERY),
    "modules/04_discovery/mirdp2/04C_miRDeep-P2_prepare.zip": ("modules/04_discovery/mirdp2", *DISCOVERY),
    "modules/04_discovery/mirdp2/05_prepare_precursors.zip": ("modules/04_discovery/mirdp2/05_prepare_precursors", *DISCOVERY),
}
for name in ("mirador", "mirdp2", "srnaminer"):
    ZIP_SCOPES[f"modules/04_discovery/{name}.zip"] = (f"modules/04_discovery/{name}", *DISCOVERY)
for name in ("05_consensus", "06_validation", "07_quantification", "08_differential_expression", "09_target_prediction", "10_degradome"):
    ZIP_SCOPES[f"modules/{name}.zip"] = (f"modules/{name}",)
ZIP_SCOPES["modules/10_degradome.zip"] += ("setup.sh", "reset_micromamba_envs.sh", "README.md")
TAR_SCOPES = {name: INSTALL for name in ("target_tools", "environment_setup")}
for name in ("01a_raw_qc", "07_quantification", "08_differential_expression", "09_target_prediction", "10_degradome"):
    TAR_SCOPES[name] = (f"modules/{name}",)
# 降解组首次接入需要正常安装入口和新环境定义；轻量包也必须能独立补齐这部分代码。
# 不携带公共程序包、分析结果或已填写的运行配置。
TAR_SCOPES["10_degradome"] += ("setup.sh", "reset_micromamba_envs.sh", "README.md")
TAR_SCOPES["reset_environment"] = ("reset_micromamba_envs.sh", "DELETE_ENVIRONMENT_COMMANDS.md")
# 已有完整工程的轻量更新：不重复上传已交付的大型 Rfam FASTA。
TAR_SCOPES["workflow_update"] = (
    "setup.sh", "run_pipeline.sh", "reset_micromamba_envs.sh", "DELETE_ENVIRONMENT_COMMANDS.md",
    "software/README.md", "software/SOURCE_MANIFEST.tsv", "README.md", "START_PEPLINE.md", "SERVER_RUN_COMMANDS.md",
    "PORTABILITY_VALIDATION.md", "MODULE_INTERFACE.md", "CHANGELOG_IMPROVEMENTS.md", "modules/README.md",
    *(f"modules/{p.name}" for p in sorted((ROOT / "modules").iterdir()) if p.is_dir() and p.name != "04_discovery"),
    *(f"modules/04_discovery/{p.name}" for p in sorted((ROOT / "modules/04_discovery").iterdir()) if p.name != "mirdp2"),
    *(f"modules/04_discovery/mirdp2/{p.name}" for p in sorted((ROOT / "modules/04_discovery/mirdp2").iterdir()) if p.name != "inputs"),
)


def inventory():
    files = []
    for folder, dirs, names in os.walk(ROOT, followlinks=False):
        base = Path(folder)
        dirs[:] = sorted(d for d in dirs if d not in OMIT_DIRS and not d.startswith("results_")
                         and base / d not in PIXI_STATE
                         and (d != "inputs" or base == ROOT / "modules/04_discovery/mirdp2"))
        for directory in dirs:
            if (base / directory).is_symlink():
                raise ValueError(f"代码包不能隐式链接旧工程：{base / directory}")
        for name in sorted(names):
            path = base / name
            rel = path.relative_to(ROOT).as_posix()
            if rel in CONFIGS or name.startswith("._") or name in {".DS_Store", "RUN_STATUS.md"}:
                continue
            if name.endswith((".zip", ".pyc", ".pyo", ".partial")) or name == "MIRNA_56_counts_report.html":
                continue
            if path.is_symlink():
                raise ValueError(f"代码包不能隐式链接旧工程：{path}")
            files.append(path)
    return files


def digest(stream):
    value = hashlib.sha256()
    for block in iter(lambda: stream.read(1024 * 1024), b""):
        value.update(block)
    return value.hexdigest()


def select(files, scopes):
    return [p for p in files if any(p == ROOT / s or ROOT / s in p.parents for s in (*scopes, *COMMON))]


def build(target, files, backup):
    temporary = target.with_name(target.name + ".partial")
    names = {f"{PREFIX}/{p.relative_to(ROOT).as_posix()}": p for p in files}
    if target.suffix == ".zip":
        with zipfile.ZipFile(temporary, "w", zipfile.ZIP_DEFLATED, compresslevel=1) as archive:
            for name, path in names.items():
                archive.write(path, name)
        with zipfile.ZipFile(temporary) as archive:
            assert archive.namelist() == list(names)
            for name, path in names.items():
                with archive.open(name) as data, path.open("rb") as local:
                    assert digest(data) == digest(local), name
    else:
        with tarfile.open(temporary, "w:gz", compresslevel=1) as archive:
            for name, path in names.items():
                info = archive.gettarinfo(str(path), name)
                info.uid = info.gid = 0
                info.uname = info.gname = ""
                with path.open("rb") as data:
                    archive.addfile(info, data)
        with tarfile.open(temporary) as archive:
            assert archive.getnames() == list(names)
            for member in archive:
                with archive.extractfile(member) as data, names[member.name].open("rb") as local:
                    assert digest(data) == digest(local), member.name
    if target.exists():
        saved = backup / target.relative_to(WORKSPACE)
        saved.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(target, saved)
    temporary.replace(target)
    target.chmod(0o644)
    print(f"已校验 {len(files)} 文件：{target}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--execute", action="store_true", help="实际生成；默认只列出目标")
    args = parser.parse_args()
    files = inventory()
    targets = [(ROOT / name, select(files, scopes)) for name, scopes in ZIP_SCOPES.items()]
    targets += [(WORKSPACE / f"{PREFIX}_{name}_linux.tar.gz", select(files, scopes)) for name, scopes in TAR_SCOPES.items()]
    targets.append((WORKSPACE / f"{PREFIX}_full_code_linux.tar.gz", files))
    if not args.execute:
        for target, included in targets:
            print(f"{target}: {len(included)} 文件")
        return
    backup = Path(tempfile.mkdtemp(prefix="plant-mirna-release-backup-"))
    print(f"旧压缩包备份：{backup}", flush=True)
    for target, included in targets:
        build(target, included, backup)
    # 同步曾交付的小包，避免旧下载链接继续分发过期的安装入口。
    previous_small_pack = WORKSPACE / f"{PREFIX}_mirdp2_inputs_fix.tar.gz"
    if previous_small_pack.exists():
        build(previous_small_pack, select(files, TAR_SCOPES["workflow_update"]), backup)
    # 现有展开安装包同步同一份文件；只更新交付文件，不删除用户额外文件。
    expanded = WORKSPACE / f"{PREFIX}_target_tools_linux"
    if expanded.is_dir():
        for path in select(files, INSTALL):
            dest = expanded / path.relative_to(ROOT)
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(path, dest)


if __name__ == "__main__":
    main()
