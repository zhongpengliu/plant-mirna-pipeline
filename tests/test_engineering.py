"""工程化约束：配置集中校验、单一词汇表、统一工具调用、统一输出目录、plain 分支与 v2.1.12 命令一致。"""
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

import pytest

from conftest import TREE, make_project, run
import detect
import library_structure
import pipeline_config
import project

DIRECT = {"MIRNA_ENV_BACKEND": "direct"}


def write(tmp_path, text):
    path = tmp_path / "c.yaml"
    path.write_text(text)
    return pipeline_config.load_config(path)


# ---- 配置 ----
def test_config_typos_are_errors(tmp_path):
    errors = pipeline_config.check(write(tmp_path, "library_structur: plain\numi:\n  dedupe: none\n"))
    assert any("library_structur" in e for e in errors) and any("umi.dedupe" in e for e in errors)


def test_config_value_validation(tmp_path):
    errors = pipeline_config.check(write(tmp_path, "umi:\n  dedup: umi_tools\nmiRador:\n  parallel_libraries: 0\n"))
    assert any("umi.dedup" in e for e in errors) and any("miRador" in e for e in errors)
    with pytest.raises(ValueError):
        pipeline_config.load_checked(tmp_path / "c.yaml")


def test_shipped_config_is_valid():
    assert pipeline_config.check(pipeline_config.load_config(TREE / "config/config.yaml")) == []


def test_discovery_resources_rules(tmp_path):
    """04 资源段的规则与 v2.1.12 解析器一致：仅正整数、仅已知字段、必填字段、至少一段。"""
    ok = write(tmp_path, "miRador:\n  parallel_libraries: 4\n  bowtie_threads_per_library: 16\n"
                         "sRNAminer:\n  threads: 64\n")
    assert pipeline_config.discovery_resources(ok) == {
        "miRador": {"parallel_libraries": 4, "bowtie_threads_per_library": 16}, "sRNAminer": {"threads": 64}}
    for bad in ("miRador:\n  parallel_libraries: 4\n",                       # 缺必填
                "ShortStack:\n  prepare_parallel_libraries: -1\n",           # 非正整数
                "ShortStack:\n  prepare_parallel_libraries: 2\n  foo: 1\n",  # 未知字段
                "library_structure: auto\n"):                                # 一段都没有
        with pytest.raises(ValueError):
            pipeline_config.discovery_resources(write(tmp_path, bad))


def test_detector_override_typo_rejected(tmp_path):
    config = write(tmp_path, "library_detection:\n  detectors:\n    random_4n:\n      min_insert: 10\n")
    with pytest.raises(detect.DetectionError, match="min_insert"):
        detect.detector_params(detect.available_detectors(), detect.detection_settings(config))


def test_discovery_uses_shared_parser():
    spec = importlib.util.spec_from_file_location("discovery", TREE / "modules/04_discovery/lib/discovery.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assert module.RESOURCE_FIELDS is pipeline_config.DISCOVERY_RESOURCES
    assert "def _strip_comment" not in (TREE / "modules/04_discovery/lib/discovery.py").read_text()


# ---- 单一词汇表 ----
def test_vocabulary_single_source():
    assert set(detect.available_detectors()) == set(library_structure.TYPES)
    assert pipeline_config.LIBRARY_TYPES == ("auto", *library_structure.TYPES)
    assert library_structure.UMI_TYPES <= set(library_structure.TYPES)
    for path in (TREE / "modules/02_trim_clean").glob("*.py"):
        text = path.read_text()
        assert "BAD_ADAPTER" not in text and "TRIM_MODES = " not in text, path
    assert "DEFAULT_PATTERNS" not in (TREE / "modules/02_trim_clean/lib/umi_dedup_fastq.py").read_text()


@pytest.mark.parametrize("seq,ok", [("TGGAATTCTCGG", True), ("tggaattc", True), ("UNKNOWN", False),
                                    ("NA", False), ("", False), (None, False), ("ACGT", False)])
def test_valid_adapter(seq, ok):
    assert library_structure.valid_adapter(seq) is ok


def test_load_rejects_unknown_type(tmp_path, fastqs):
    root, outdir = make_project(tmp_path, [("A", fastqs[("plain", 1)])])
    assert run(["bash", "modules/01b_library_structure/steps/01_detect.sh"], root, DIRECT).returncode == 0
    path = outdir / "01b_library_structure/library_structure.json"
    data = json.loads(path.read_text())
    data["library_structure"] = "truseq_v9"
    path.write_text(json.dumps(data))
    res = run(["python3", "scripts/library_structure.py", "check"], root, DIRECT)
    assert res.returncode != 0 and "缺少判定类型" in res.stderr


# ---- 统一输出目录 ----
def test_module_outdir(tmp_path):
    assert project.module_outdir({}, "01b_library_structure", tmp_path) == \
        tmp_path.resolve() / "modules/01b_library_structure/results"
    assert project.module_outdir({"MIRNA_OUTDIR": "/data/run1"}, "07_quantification") == Path("/data/run1/07_quantification")
    with pytest.raises(ValueError):
        project.module_outdir({"MIRNA_OUTDIR": "rel/run"}, "x")


def test_report_rejects_unregistered_project_and_stale_completion(tmp_path,fastqs):
    root,_=make_project(tmp_path,[("A",fastqs[("plain",1)])])
    stale=root/'modules/01b_library_structure/results';stale.mkdir(parents=True);(stale/'complete.done').write_text('old\n')
    res=run([sys.executable,'modules/12_report/lib/collect.py','check','--root',str(root)],root,DIRECT)
    assert res.returncode!=0 and 'producer version mismatch' in res.stdout+res.stderr
    assert not (root/'modules/12_report/results/report').exists()


# ---- 统一工具调用 / Shell 规范 ----
def shell_scripts():
    return [p for p in TREE.rglob("*.sh") if not {"tests", ".pixi", "tools"} & set(p.relative_to(TREE).parts)]


def test_shell_syntax_and_single_tool_runner():
    offenders = []
    for path in shell_scripts():
        assert subprocess.run(["bash", "-n", str(path)]).returncode == 0, path
        text = path.read_text()
        code = "\n".join(line for line in text.splitlines() if not line.lstrip().startswith("#"))
        if re.search(r"\b(micromamba|pixi) (run|list)\b", code) and path.name != "mirna_env.sh":
            offenders.append(str(path.relative_to(TREE)))
    assert offenders == [], f"请改用 mirna_env：{offenders}"


def fake_pixi_workspace(tmp_path, envs=("mirna-qc",), prefix_root=None):
    """假工作区：pixi.toml + .pixi/envs/<env>/conda-meta + 回显参数与 PIXI_* 变量的假 pixi（被调用时留下 called 标记）。"""
    ws = tmp_path / "ws"
    (ws / "tools/pixi/bin").mkdir(parents=True)
    (ws / "pixi.toml").write_text("")
    for env in envs:
        meta = ws / ".pixi/envs" / env / "conda-meta"
        meta.mkdir(parents=True)
        (meta / "pixi_env_prefix").write_text(f"{prefix_root or ws}/.pixi/envs/{env}/conda-meta")
    fake = ws / "tools/pixi/bin/pixi"
    fake.write_text(f'#!/bin/sh\ntouch "{tmp_path}/called"\necho "$PIXI_HOME" "$PIXI_CACHE_DIR" "$PIXI_CONFIG_FILE" "$@"\n')
    fake.chmod(0o755)
    clean = {k: v for k, v in os.environ.items() if not k.startswith(("MIRNA_PIXI", "PIXI_"))}
    return ws, {**clean, "MIRNA_PIXI_MANIFEST": str(ws / "pixi.toml"), "MIRNA_ENV_BACKEND": "pixi"}


def shell_env(env, *args):
    script = f'source "{TREE}/scripts/mirna_env.sh"; mirna_env "$@"'
    return subprocess.run(["bash", "-c", script, "_", *args], capture_output=True, text=True, env=env)


def test_tool_cmd(monkeypatch, tmp_path):
    ws, env = fake_pixi_workspace(tmp_path)
    monkeypatch.setattr(os, "environ", env)
    state = ws / "tools/pixi"
    assert project.tool_cmd("mirna-qc", "cutadapt", 3) == [
        "env", f"PIXI_HOME={state}/home", f"PIXI_CACHE_DIR={state}/cache", f"PIXI_CONFIG_FILE={state}/config.toml",
        str(state / "bin/pixi"), "run", "--frozen", "--no-install", "--manifest-path", str(ws / "pixi.toml"),
        "-e", "mirna-qc", "-x", "cutadapt", "3"]
    env["MIRNA_PIXI_ROOT"] = str(tmp_path / "shared")   # 程序与缓存可放共享目录；配置仍随代码
    (tmp_path / "shared/bin").mkdir(parents=True)
    (tmp_path / "shared/bin/pixi").symlink_to(state / "bin/pixi")
    assert project.tool_cmd("mirna-qc", "x")[1:5] == [f"PIXI_HOME={tmp_path}/shared/home", f"PIXI_CACHE_DIR={tmp_path}/shared/cache",
                                                      f"PIXI_CONFIG_FILE={state}/config.toml", f"{tmp_path}/shared/bin/pixi"]
    env["MIRNA_ENV_BACKEND"] = "micromamba"
    assert project.tool_cmd("mirna-qc", "cutadapt", 3) == ["micromamba", "run", "-n", "mirna-qc", "cutadapt", "3"]
    env["MIRNA_ENV_BACKEND"] = "direct"
    assert project.tool_cmd("mirna-qc", "cutadapt", Path("/x")) == ["cutadapt", "/x"]


def test_mirna_env_matches_tool_cmd(tmp_path):
    """Shell 与 Python 两个入口生成相同的 pixi 命令与 PIXI_* 变量；micromamba / direct 同理。"""
    ws, env = fake_pixi_workspace(tmp_path)
    fake_mm = tmp_path / "micromamba"
    fake_mm.write_text('#!/bin/sh\necho micromamba "$@"\n')
    fake_mm.chmod(0o755)
    env["PATH"] = f"{tmp_path}:{env['PATH']}"
    for backend in ("pixi", "micromamba", "direct"):
        env["MIRNA_ENV_BACKEND"] = backend
        out = shell_env(env, "mirna-qc", "echo", "hi").stdout.split()
        argv = subprocess.run([sys.executable, "-c", "import project; print(*project.tool_cmd('mirna-qc', 'echo', 'hi'))"],
                              capture_output=True, text=True, env={**env, "PYTHONPATH": str(TREE / "scripts")}).stdout.split()
        if backend == "pixi":   # 假 pixi 先打印三个 PIXI_* 变量值，再打印收到的参数
            argv = [a.split("=", 1)[1] for a in argv[1:4]] + argv[5:]
        assert out == (argv if backend != "direct" else ["hi"]), backend
    env["MIRNA_ENV_BACKEND"] = "conda"
    assert shell_env(env, "mirna-qc", "true").returncode == 2


def test_pixi_never_installs_at_run_time(tmp_path, monkeypatch):
    """计算节点不联网：环境缺失或目录已搬动时立即失败并提示登录节点操作，绝不调用 pixi（因而不会安装）。"""
    ws, env = fake_pixi_workspace(tmp_path, envs=("mirna-qc",))
    res = shell_env(env, "mirna-core", "python3", "-V")
    assert res.returncode == 3 and "登录节点" in res.stderr and "setup.sh" in res.stderr
    assert not (tmp_path / "called").exists()
    monkeypatch.setattr(os, "environ", env)
    with pytest.raises(SystemExit, match="登录节点"):
        project.tool_cmd("mirna-core", "python3")
    assert "--no-install" in project.tool_cmd("mirna-qc", "x") and "--frozen" in project.tool_cmd("mirna-qc", "x")
    # 目录搬动：环境记录的位置与当前工作区不同 → 提示离线重建
    moved = tmp_path / "moved"
    ws2, env2 = fake_pixi_workspace(moved, prefix_root="/old/place")
    res = shell_env(env2, "mirna-qc", "true")
    assert res.returncode == 3 and "setup.sh --rebuild" in res.stderr and not (moved / "called").exists()
    monkeypatch.setattr(os, "environ", env2)
    with pytest.raises(SystemExit, match=r"setup\.sh --rebuild"):
        project.tool_cmd("mirna-qc", "true")
    # 未下载 pixi：同样立即失败
    (ws / "tools/pixi/bin/pixi").unlink()
    res = shell_env(env, "mirna-qc", "true")
    assert res.returncode == 127 and "setup.sh" in res.stderr


def test_real_pixi_no_install_does_not_install(tmp_path):
    """真实 pixi：环境目录不存在时 run --frozen --no-install 报错退出，不创建环境（需代码树内已下载 pixi）。"""
    _, _, pixi, root = project.pixi_paths()
    if not os.access(pixi, os.X_OK):
        pytest.skip("代码树内未下载 pixi（setup.sh）")
    for name in ("pixi.toml", "pixi.lock"):
        shutil.copy(TREE / name, tmp_path / name)
    env = {**os.environ, "PIXI_HOME": str(root / "home"), "PIXI_CACHE_DIR": str(root / "cache"),
           "PIXI_CONFIG_FILE": str(TREE / "tools/pixi/config.toml"), "PIXI_OFFLINE": "1"}
    res = subprocess.run([str(pixi), "run", "--frozen", "--no-install", "--manifest-path", str(tmp_path / "pixi.toml"),
                          "-e", "mirna-qc", "-x", "cutadapt", "--version"], capture_output=True, text=True, env=env, timeout=120)
    assert res.returncode != 0 and not (tmp_path / ".pixi/envs/mirna-qc").exists(), res.stdout + res.stderr


def test_pixi_manifest_in_sync_with_envs():
    """envs/*.yml 是唯一依赖来源：pixi.toml 必须由 scripts/pixi_manifest.py 生成且未手改。"""
    res = subprocess.run([sys.executable, str(TREE / "scripts/pixi_manifest.py"), "--check"], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    names = sorted(line.split(":", 1)[1].strip() for p in (TREE / "envs").glob("*.yml")
                   for line in p.read_text().splitlines() if line.startswith("name:"))
    toml = (TREE / "pixi.toml").read_text()
    assert all(f"[feature.{n}.dependencies]" in toml for n in names) and (TREE / "pixi.lock").exists()


# ---- plain 分支与 v2.1.12 逐字一致 ----
def legacy_command(adapter_args, link, results, cores=2):
    """v2.1.12 modules/02_trim_clean/lib/run_samples.py 第 74–77 行的命令（去掉 micromamba 前缀）。"""
    return ["trim_galore", *adapter_args, "--length", "18", "--max_length", "26", "--quality", "20",
            "--stringency", "3", "--phred33", "--cores", str(cores), "--fastqc",
            "--output_dir", str(results), str(link)]


@pytest.mark.parametrize("trim_mode,adapter", [("small_rna", None), ("explicit", "TGGAATTCTCGGGTGCCAAGG")])
def test_plain_branch_identical_to_v2_1_12(tmp_path, fastqs, trim_mode, adapter):
    root, _ = make_project(tmp_path, [("A", fastqs[("plain", 1)])], trim_mode=trim_mode)
    if adapter:
        samples = root / "config/samples.tsv"
        samples.write_text(samples.read_text().replace("\tUNKNOWN\tUNKNOWN\n", f"\t{adapter}\tUNKNOWN\n"))
    assert run(["bash", "modules/01b_library_structure/steps/01_detect.sh"], root, DIRECT).returncode == 0
    code = """
import sys, json; sys.path[:0] = ['scripts', 'modules/02_trim_clean/lib']
from pathlib import Path
from project import load_samples, settings
import library_structure, branches
r = Path('.').resolve(); rows = load_samples(r); lib = library_structure.load(r, rows)
p = branches.build_plan(rows[0], lib, settings(r), r / 'modules/02_trim_clean', 2, Path('/in/A.fq.gz'))
print(json.dumps(p.steps))
"""
    steps = json.loads(run(["python3", "-c", code], root, DIRECT, check=True).stdout)
    expected = legacy_command(["--adapter", adapter] if adapter else ["--small_rna"], "/in/A.fq.gz",
                              root.resolve() / "modules/02_trim_clean/results")
    assert steps == [["trim_galore", expected]]
