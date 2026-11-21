import sys
"""02 按 library_structure.json 分支：命令计划（无需外部软件）+ 端到端集成（需要 mirna-qc 软件）。

集成测试的工具来源（任选其一，否则跳过并注明原因）：
  MIRNA_TEST_TOOLS=pixi         用代码树 pixi.toml 的 mirna-core / mirna-qc 环境（MIRNA_ENV_BACKEND=pixi，默认后端）
  MIRNA_TEST_TOOLS=micromamba   用 micromamba run -n mirna-core / mirna-qc（服务器已有环境的回退后端）
  MIRNA_TEST_QC_BIN=/path/bin   直接用该目录下的 cutadapt / trim_galore / umi_tools / fastqc（MIRNA_ENV_BACKEND=direct）
"""
import gzip
import json
import os
from pathlib import Path
import random
import shutil
import subprocess

import pytest

from conftest import TREE, make_project, run
import make_synthetic
import umi_dedup_fastq

DIRECT = {"MIRNA_ENV_BACKEND": "direct"}


def write_json(outdir, data):
    d = outdir / "01b_library_structure"
    d.mkdir(parents=True, exist_ok=True)
    (d / "library_structure.json").write_text(json.dumps(data))


def detect_in_project(root):
    return run(["bash", "modules/01b_library_structure/steps/01_detect.sh"], root, DIRECT)


# ---------------- 无外部软件的测试 ----------------
def test_missing_json_stops_02(tmp_path, fastqs):
    root, _ = make_project(tmp_path, [("A", fastqs[("plain", 1)])])
    res = run(["bash", "modules/02_trim_clean/steps/01_trim.sh"], root, DIRECT)
    assert res.returncode != 0
    assert "01b" in res.stdout + res.stderr and "缺少" in res.stdout + res.stderr


def test_01b_run_sh_writes_to_outdir(tmp_path, fastqs):
    root, outdir = make_project(tmp_path, [("A", fastqs[("random_4n", 1)]), ("B", fastqs[("random_4n", 2)])])
    res = detect_in_project(root)
    assert res.returncode == 0, res.stdout + res.stderr
    data = json.loads((outdir / "01b_library_structure/library_structure.json").read_text())
    assert data["library_structure"] == "random_4n"
    assert not (root / "modules/01b_library_structure/results").exists()   # 不写进代码树
    assert (outdir / "01b_library_structure/logs/run.log").exists()


def test_01b_run_sh_conflict_exit3(tmp_path, fastqs):
    root, outdir = make_project(tmp_path, [("A", fastqs[("plain", 1)]), ("B", fastqs[("cats", 1)])])
    res = detect_in_project(root)
    assert res.returncode == 3
    assert (outdir / "01b_library_structure/library_structure.failed.json").exists()
    assert not (outdir / "01b_library_structure/library_structure.json").exists()


def test_json_sample_mismatch_rejected(tmp_path, fastqs):
    root, outdir = make_project(tmp_path, [("A", fastqs[("plain", 1)])])
    assert detect_in_project(root).returncode == 0
    samples = root / "config/samples.tsv"
    samples.write_text(samples.read_text().replace("\tA\t", "\tA\t").replace("A\tG0", "A2\tG0"))
    res = run(["python3", "scripts/library_structure.py", "check"], root, DIRECT)
    assert res.returncode != 0 and "重跑 01b" in res.stderr


def test_legacy_umi_mode_conflict(tmp_path, fastqs):
    root, _ = make_project(tmp_path, [("A", fastqs[("qiaseq_umi", 1)])], extra_env='MIRNA_UMI_MODE="none"\n')
    assert detect_in_project(root).returncode == 0
    res = run(["python3", "scripts/check_library_config.py"], root, DIRECT)
    assert res.returncode != 0 and "MIRNA_UMI_MODE=none" in res.stderr


def _plans(tmp_path, fastqs, kind, trim_mode="library_structure"):
    root, _ = make_project(tmp_path, [("A", fastqs[(kind, 1)])], trim_mode=trim_mode)
    assert detect_in_project(root).returncode == 0
    code = """
import sys, json
sys.path.insert(0, 'scripts'); sys.path.insert(0, 'modules/02_trim_clean/lib')
from pathlib import Path
from project import load_samples, settings
import library_structure, branches
cfg = settings(Path('.').resolve()); rows = load_samples(Path('.').resolve())
lib = library_structure.load(Path('.').resolve(), rows)
p = branches.build_plan(rows[0], lib, cfg, Path('modules/02_trim_clean').resolve(), 2, Path('in.fq.gz'))
print(json.dumps({'branch': p.branch, 'steps': p.steps, 'notes': p.notes, 'final': str(p.final)}))
"""
    res = run(["python3", "-c", code], root, DIRECT)
    return res


@pytest.mark.parametrize("kind,steps", [
    ("plain", ["trim_galore"]),
    ("umi_in_header", ["trim_galore", "umi_dedup", "fastqc"]),
    ("qiaseq_umi", ["umi_tools_extract", "cutadapt_quality_length", "umi_dedup", "fastqc"]),
    ("random_4n", ["cutadapt_adapter", "cutadapt_trim_4n", "fastqc"]),
    ("cats", ["cutadapt_cats", "fastqc"]),
])
def test_branch_plans(tmp_path, fastqs, kind, steps):
    res = _plans(tmp_path, fastqs, kind)
    assert res.returncode == 0, res.stderr
    plan = json.loads(res.stdout)
    assert [s[0] for s in plan["steps"]] == steps
    flat = [" ".join(s[1]) for s in plan["steps"]]
    assert plan["final"].endswith("modules/02_trim_clean/results/A_trimmed.fq.gz")
    if kind == "random_4n":
        assert "-a TGGAATTCTCGGGTGCCAAGG" in flat[0] and "-m 26" in flat[0]
        assert "-u 4 -u -4 -m 18 -M 26" in flat[1]
    if kind == "cats":
        assert "-u 3" in flat[0] and "--poly-a" in flat[0] and "-a GATCGGAAGAGCACACGTCT" in flat[0]
    if kind == "qiaseq_umi":
        assert "(?P<discard_1>AACTGTAGGCACCATCAAT){s<=2}(?P<umi_1>.{12})" in flat[0]
    if kind == "plain":
        assert "--adapter TGGAATTCTCGGGTGCCAAGG" in flat[0] and "--fastqc" in flat[0]


def test_small_rna_mode_keeps_legacy_command(tmp_path, fastqs):
    res = _plans(tmp_path, fastqs, "plain", trim_mode="small_rna")
    plan = json.loads(res.stdout)
    argv = plan["steps"][0][1]
    assert argv[:4] == ["trim_galore", "--small_rna", "--length", "18"]
    assert argv[-4:-1] == ["--fastqc", "--output_dir", str(Path(plan["final"]).parent)]


def test_small_rna_mode_rejects_other_adapter(tmp_path):
    """01b 检测到 NEB 接头时，small_rna 模式会用错接头 → 必须停止。"""
    rng = random.Random(5)
    path = tmp_path / "neb.fq.gz"
    with gzip.open(path, "wt") as out:
        for i, (h, s) in enumerate(make_synthetic.make_reads("plain", 20000, 7)):
            s = s.replace("TGGAATTCTCGGGTGCCAAGG", "AGATCGGAAGAGCACACGTC")
            out.write(f"@{h}\n{s}\n+\n{'I' * len(s)}\n")
    root, _ = make_project(tmp_path, [("A", path)], trim_mode="small_rna")
    assert detect_in_project(root).returncode == 0
    res = run(["python3", "-c", """
import sys; sys.path.insert(0,'scripts'); sys.path.insert(0,'modules/02_trim_clean/lib')
from pathlib import Path
from project import load_samples, settings
import library_structure, branches
r = Path('.').resolve(); rows = load_samples(r); lib = library_structure.load(r, rows)
branches.build_plan(rows[0], lib, settings(r), r/'modules/02_trim_clean', 1, Path('x'))
"""], root, DIRECT)
    assert res.returncode != 0 and "AGATCGGAAGAG" in res.stderr and "small_rna" in res.stderr
    del rng


def test_umi_dedup_unit(tmp_path):
    src = tmp_path / "in.fq"
    src.write_text("@r1_AAAAAAAAAAAA x\nACGT\n+\nIIII\n@r2_AAAAAAAAAAAA x\nACGT\n+\nIIII\n"
                   "@r3_CCCCCCCCCCCC x\nACGT\n+\nIIII\n@r4_AAAAAAAAAAAA x\nACGG\n+\nIIII\n")
    pattern = [r"^\S*_([ACGTN]+)(?=\s|$)"]
    stats = umi_dedup_fastq.dedup(str(src), str(tmp_path / "out.fq"), pattern)
    assert stats["reads_in"] == 4 and stats["reads_out"] == 3 and stats["duplicates_removed"] == 1
    assert (tmp_path / "out.fq").read_text().count("@") == 3
    (tmp_path / "bad.fq").write_text("@r1\nACGT\n+\nIIII\n")
    with pytest.raises(ValueError):
        umi_dedup_fastq.dedup(str(tmp_path / "bad.fq"), str(tmp_path / "o2.fq"), pattern)
    with pytest.raises(ValueError):   # 不再内置默认正则：必须由 02 按 01b 结论传入
        umi_dedup_fastq.dedup(str(src), str(tmp_path / "o3.fq"), [])


def test_current_forward_plan_and_retired_legacy_entry(tmp_path, fastqs):
    root,_=make_project(tmp_path,[("A",fastqs[("plain",1)])])
    seq=run([sys.executable,'scripts/workflow.py','plan'],root,DIRECT,check=True).stdout
    assert seq.index('01a_raw_qc') < seq.index('01b_library_structure') < seq.index('01c_mirtrace') < seq.index('02_trim_clean')
    for args in [[],['--list'],['--dry-run','--from','01b','--to','02']]:
        res=run(['bash','run_pipeline.sh']+args,root,DIRECT)
        assert res.returncode==2 and 'workflow.sh' in res.stderr


def test_unimplemented_planned_switch_still_rejected(tmp_path,fastqs):
    root,_=make_project(tmp_path,[("A",fastqs[("plain",1)])])
    cfg=root/'config/config.yaml';cfg.write_text(cfg.read_text()+'degradome:\n  skip_if_missing: true\n')
    res=run([sys.executable,'scripts/pipeline_config.py','check'],root,DIRECT)
    assert res.returncode!=0 and 'planned' in res.stdout+res.stderr


# ---------------- 端到端集成（需要软件） ----------------
def tool_env():
    backend = os.environ.get("MIRNA_TEST_TOOLS")
    if backend == "pixi":
        # 工程副本共用代码树的 pixi（与服务器上 MIRNA_PIXI_MANIFEST 指向共享安装相同）；
        # 环境缺失时 mirna_env 不会安装，这里直接跳过并说明
        env = {"MIRNA_ENV_BACKEND": "pixi", "MIRNA_PIXI_MANIFEST": str(TREE / "pixi.toml")}
        for env_name, tool in (("mirna-qc", "cutadapt"), ("mirna-core", "python3")):
            res = run_tool(env, tool, env_name)
            if res.returncode:
                pytest.skip(f"MIRNA_TEST_TOOLS=pixi 但 {env_name} 不可用：{res.stderr.strip()[-300:]}")
        return env
    if backend == "micromamba":
        if not shutil.which("micromamba"):
            pytest.skip("MIRNA_TEST_TOOLS=micromamba 但 PATH 中没有 micromamba")
        return {"MIRNA_ENV_BACKEND": "micromamba"}
    qc_bin = os.environ.get("MIRNA_TEST_QC_BIN")
    if qc_bin and Path(qc_bin, "cutadapt").exists():
        return {"MIRNA_ENV_BACKEND": "direct", "PATH": f"{qc_bin}:{os.environ['PATH']}"}
    pytest.skip("未提供 mirna-qc 软件（设置 MIRNA_TEST_TOOLS=pixi|micromamba 或 MIRNA_TEST_QC_BIN）")


def run_tool(env, name, env_name="mirna-qc", args=("--version",)):
    """经 scripts/mirna_env.sh 运行工具，与模块脚本走同一调用路径。"""
    cmd = 'source "$1"; shift; mirna_env "$@"'
    argv = ["bash", "-c", cmd, "_", str(TREE / "scripts/mirna_env.sh"), env_name, name, *args]
    return subprocess.run(argv, capture_output=True, text=True, env={**os.environ, **env})


def has_tool(env, name, env_name="mirna-qc", args=("--version",)):
    return run_tool(env, name, env_name, args).returncode == 0


def read_seqs(path):
    with gzip.open(path, "rt") as handle:
        lines = handle.read().splitlines()
    return lines[0::4], lines[1::4]


def pool():
    mirnas, _ = make_synthetic.build_pool(random.Random(12345))
    return set(mirnas)


@pytest.mark.parametrize("kind", ["plain", "umi_in_header", "qiaseq_umi", "random_4n", "cats"])
def test_02_end_to_end(tmp_path, fastqs, kind):
    env = tool_env()
    needed = ["cutadapt", "fastqc"] + (["trim_galore"] if kind in ("plain", "umi_in_header") else []) + \
        (["umi_tools"] if kind == "qiaseq_umi" else [])
    missing = [t for t in needed if not has_tool(env, t)]
    if missing:
        pytest.skip(f"缺少软件：{', '.join(missing)}")
    root, outdir = make_project(tmp_path, [("A", fastqs[(kind, 1)]), ("B", fastqs[(kind, 2)])])
    r1 = run(["bash", "modules/01b_library_structure/steps/01_detect.sh"], root, env)
    assert r1.returncode == 0, r1.stdout + r1.stderr
    r2 = run(["bash", "modules/02_trim_clean/steps/01_trim.sh"], root, env)
    assert r2.returncode == 0, r2.stdout + r2.stderr
    results = root / "modules/02_trim_clean/results"
    known = pool()
    if kind == "cats":   # CATS 固有限制：polyA 修剪同时去掉 miRNA 自身 3′ 端的 A
        known = {s.rstrip("A") for s in known}
    for sample in ("A", "B"):
        clean = results / f"{sample}_trimmed.fq.gz"
        assert clean.exists() and (results / f"{sample}_trimmed_fastqc.zip").exists()
        headers, seqs = read_seqs(clean)
        assert seqs and all(18 <= len(s) <= 26 for s in seqs)
        exact = sum(s in known for s in seqs) / len(seqs)
        # 合成数据约 70% 为已知 miRNA，其余为 24 nt siRNA；切割正确时精确命中率接近 0.7
        assert exact > 0.6, f"{kind} {sample} 命中率 {exact:.3f}"
        if kind in ("qiaseq_umi", "umi_in_header"):
            assert all(len(h.split()[0].rsplit("_", 1)[-1]) == 12 for h in headers)
        if kind == "qiaseq_umi":
            assert len(seqs) == len({(h.split()[0].rsplit('_', 1)[-1], s) for h, s in zip(headers, seqs)})
    assert not (results / "_work").exists()
    report = (results / "branch_report.tsv").read_text().splitlines()
    assert len(report) == 3 and all(f"\t{kind}\t" in line for line in report[1:])
    if kind == "qiaseq_umi":
        cols = dict(zip(report[0].split("\t"), report[1].split("\t")))
        assert 0.1 < float(cols["duplicate_fraction"]) < 0.3
    used = json.loads((results / "library_structure.used.json").read_text())
    assert used["library_structure"] == kind
    # 02_check 的残留探针来自 01b
    probe = run(["python3", "modules/02_trim_clean/lib/branches.py", "probe"], root, DIRECT, check=True).stdout
    expected = {"qiaseq_umi": "AACTGTAGGCAC", "cats": "GATCGGAAGAGC"}.get(kind, "TGGAATTCTCGG")
    assert probe.splitlines() == [f"A\t{expected}", f"B\t{expected}"]
    # 重跑 02 必须拒绝覆盖（与 v2.1.12 相同）
    again = run(["bash", "modules/02_trim_clean/steps/01_trim.sh"], root, env)
    assert again.returncode != 0 and "已有 clean FASTQ" in again.stdout + again.stderr
    if has_tool(env, "multiqc") and has_tool(env, "seqkit", args=("version",)):
        chk = run(["bash", "modules/02_trim_clean/steps/02_check.sh"], root, env)
        assert chk.returncode == 0, chk.stdout + chk.stderr
        assert (results / "qc_gate.pass").exists()
        gate = (results / "qc_gate.tsv").read_text().splitlines()
        assert all(line.endswith("PASS") for line in gate[1:]) and expected in gate[1]
    else:
        print("提示：缺少 multiqc / seqkit，未运行 02_check.sh")
