"""模块目录布局：setup.sh / config.sh / run.slurm / steps/ / lib/ / README.md / <NN>_说明文档.md。"""
import os
from pathlib import Path
import re
import shutil

import pytest

from conftest import TREE, make_project, run

DIRECT = {"MIRNA_ENV_BACKEND": "direct"}
MODULES = sorted(p for p in (TREE / "modules").iterdir() if p.is_dir() and (p / "run.slurm").exists())
ENV_NAMES = {re.search(r"^name:\s*(\S+)", p.read_text(), re.M).group(1) for p in (TREE / "envs").glob("*.yml")}


def short(module):
    return module.name.split("_", 1)[0]


def installed_envs(module):
    return set(re.search(r"^install_envs (.+)$", (module / "setup.sh").read_text(), re.M).group(1).split())


def test_every_module_has_the_standard_layout():
    names = {p.name for p in (TREE / "modules").iterdir() if p.is_dir()}
    assert {m.name for m in MODULES} == names
    for m in MODULES:
        for f in ("setup.sh", "config.sh", "run.slurm", "README.md", f"{short(m)}_说明文档.md"):
            assert (m / f).is_file(), m / f
        assert not (m / "run.sh").exists(), "模块根目录不再保留 run.sh：入口是 run.slurm"
        steps = sorted((m / "steps").glob("[0-9]*.sh"))
        assert steps, m
        for s in steps:
            assert os.access(s, os.X_OK), s
            target = re.search(r'exec bash "\$\(dirname -- "\$\{BASH_SOURCE\[0\]\}"\)/\.\./([^"]+)"', s.read_text())
            if target:   # 分支目录模块（04/09/10）的步骤只转交分支脚本
                assert (m / target.group(1)).is_file(), s
        assert "#SBATCH --output=logs/" in (m / "run.slurm").read_text()


def test_each_environment_is_owned_and_used_by_its_module():
    """setup.sh 只装本模块用到的环境；全部环境都有模块负责安装；代码里用到的环境本模块都装了。"""
    owned = set()
    for m in MODULES:
        envs = installed_envs(m)
        assert envs <= ENV_NAMES, (m, envs - ENV_NAMES)
        owned |= envs
        used = set()
        for p in m.rglob("*"):
            if p.is_file() and p.suffix in {".sh", ".py", ".R"}:
                used |= set(re.findall(r"\b(mirna-[a-z0-9]+)\b", p.read_text())) & ENV_NAMES
        assert used <= envs, (m.name, used - envs)
    assert owned == ENV_NAMES, ENV_NAMES - owned


def test_setup_steps_live_in_their_module():
    """非 conda 软件的安装脚本放在使用它的模块 lib/ 下（setup_step 相对本模块 lib/）。"""
    for m in MODULES:
        for script in re.findall(r"^setup_step (\S+)", (m / "setup.sh").read_text(), re.M):
            assert (m / "lib" / script).is_file(), (m.name, script)


def test_top_level_entry_points():
    assert (TREE / "setup.sh").is_file() and (TREE / "pixi.toml").is_file() and (TREE / "pixi.lock").is_file()
    assert not list(TREE.glob("run_00_*")) and not list(TREE.glob("reset_00_*")) and not (TREE / "modules/00_environment").exists()
    assert run(["bash", "setup.sh", "--help"], TREE).returncode == 0
    assert run(["bash", "setup.sh", "--bogus"], TREE).returncode == 2
    assert not (TREE / "modules/01_raw_qc").exists()
    assert all(re.match(r"\d\d[a-z]?_", m.name) for m in MODULES)
    assert not [m.name for m in MODULES if m.name.startswith("01_")], "阶段 01 只有子模块 01a/01b/01c"
    assert run(["bash", "setup.sh", "--check", "04"], TREE).returncode == 2
    stale = []
    for p in TREE.rglob("*"):
        rel = p.relative_to(TREE)
        if p.is_file() and not {".pixi", "tools", "notes"} & set(rel.parts) and p.name not in {"CHANGELOG_IMPROVEMENTS.md", "test_layout.py"} \
                and p.suffix in {".sh", ".py", ".md", ".html", ".toml", ".tsv", ".yml", ".template", ".slurm", ""}:
            if not {"docs","archive","tests","results","results_scientific"} & set(rel.parts) and p.suffix in {".py",".sh",".slurm"} and re.search(r"^\s*(?:source|bash|python\S*)\s+[^#\n]*(?:modules/00_environment|modules/01_raw_qc)", p.read_text(errors="ignore"), re.M):
                stale.append(str(rel))
    assert stale == [], stale
    text = (TREE / "run_pipeline.sh").read_text()
    assert "workflow.sh" in text and "exit 2" in text


def test_run_slurm_resumes_and_redoes(tmp_path, fastqs):
    root, outdir = make_project(tmp_path, [("A", fastqs[("plain", 1)])])
    module = root / "modules/01b_library_structure"
    first = run(["bash", "-c", 'source ../../scripts/module.sh "$PWD"; run_module'], module, DIRECT)
    assert first.returncode == 0, first.stderr
    status = root / "state/01b_library_structure/status.txt"
    assert status.read_text().startswith("01_detect=ok")
    assert (root / "state/pipeline/01b_library_structure.complete.done").is_file()
    again = run(["bash", "-c", 'source ../../scripts/module.sh "$PWD"; run_module'], module, DIRECT)
    assert again.returncode == 0 and "都已完成" in again.stdout
    assert "01_detect  ok" in run(["bash", "run.slurm", "--list"], module, DIRECT, check=True).stdout
    (outdir / "01b_library_structure/library_structure.json").unlink()
    redo = run(["bash", "-c", 'source ../../scripts/module.sh "$PWD"; run_module 1'], module, DIRECT)
    assert redo.returncode == 0, redo.stderr
    assert (outdir / "01b_library_structure/library_structure.json").is_file()
    bad = run(["bash", "-c", 'source ../../scripts/module.sh "$PWD"; run_module 07'], module, DIRECT)
    assert bad.returncode == 2 and "无法识别的步骤" in bad.stderr


def test_run_slurm_found_from_sbatch_spool_copy(tmp_path, fastqs):
    """sbatch 把脚本复制到 spool 目录运行：靠提交目录（SLURM_SUBMIT_DIR）找回模块。"""
    root, _ = make_project(tmp_path, [("A", fastqs[("plain", 1)])])
    spool = tmp_path / "spool"
    spool.mkdir()
    shutil.copy(root / "modules/01b_library_structure/run.slurm", spool / "slurm_script")
    module = root / "modules/01b_library_structure"
    res = run(["bash", str(spool / "slurm_script"), "--list"], module, {**DIRECT, "SLURM_SUBMIT_DIR": str(module)})
    assert res.returncode == 0 and "01_detect" in res.stdout, res.stderr
    lost = run(["bash", str(spool / "slurm_script"), "--list"], tmp_path, {**DIRECT, "SLURM_SUBMIT_DIR": str(tmp_path)})
    assert lost.returncode == 2 and ("entry_guard.sh" in lost.stderr or "模块目录内" in lost.stderr)


def test_module_config_is_loaded_and_project_env_wins(tmp_path, fastqs):
    root, _ = make_project(tmp_path, [("A", fastqs[("plain", 1)])])
    probe = root / "modules/05_consensus/steps/99_probe.sh"
    probe.write_text('source "$(dirname "$0")/../../../scripts/project.sh"; echo "skip=$MIRNA_SKIP_CONTAMINATION"\n')
    assert "skip=0" in run(["bash", str(probe)], root, DIRECT, check=True).stdout
    with (root / "config/project.env").open("a") as handle:
        handle.write("MIRNA_SKIP_CONTAMINATION=1\n")
    assert "skip=1" in run(["bash", str(probe)], root, DIRECT, check=True).stdout
