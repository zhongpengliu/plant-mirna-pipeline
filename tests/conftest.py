"""测试公共夹具：合成 FASTQ、临时工程副本。"""
import os
import json
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

TREE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TREE / "tests"))
sys.path.insert(0, str(TREE / "scripts"))
sys.path.insert(0, str(TREE / "modules/01b_library_structure/lib"))
sys.path.insert(0, str(TREE / "modules/02_trim_clean/lib"))
import make_synthetic  # noqa: E402

# 合成数据小，阈值按比例放宽（只改抽样规模，不改判定逻辑）
TEST_CONFIG = """library_structure: {mode}
library_structure_params:
  adapter_3p: {adapter}
  umi_length: {umi_length}
library_detection:
  sample_reads: 20000
  min_reads: 5000
  min_score: 0.6
  min_margin: 0.2
  enabled: [umi_in_header, qiaseq_umi, random_4n, cats, plain]
  adapter_probes: [TGGAATTCTCGG, AGATCGGAAGAGC]
  detectors:
    random_4n:
      min_inserts: 2000
    qiaseq_umi:
      min_complete_umis: 500
umi:
  dedup: exact_sequence_umi
  qiaseq_adapter_mismatches: 2
mirtrace:
  enabled: false
"""


def config_text(mode="auto", adapter="null", umi_length="null"):
    return TEST_CONFIG.format(mode=mode, adapter=adapter, umi_length=umi_length)


@pytest.fixture(scope="session")
def fastqs(tmp_path_factory):
    """每种类型两个样本（不同随机种子）。"""
    base = tmp_path_factory.mktemp("synthetic")
    out = {}
    for kind in make_synthetic.TYPES:
        for seed in (1, 2):
            path = base / f"{kind}_{seed}.fq.gz"
            make_synthetic.write(path, kind, 20000, seed)
            out[(kind, seed)] = path
    small = base / "plain_small.fq.gz"
    make_synthetic.write(small, "plain", 1000, 3)
    out[("plain_small", 1)] = small
    return out


_IGNORE = shutil.ignore_patterns(".git", "tests", "__pycache__", "*.pyc", ".pytest_cache", ".pixi", "results*", "references", "logs", "archive", "work", "state", "tools")
PIXI_STATE = TREE / "tools/pixi"


def ignore_tree(folder, names):
    """工程副本不复制 pixi 环境、程序与包缓存（GB 级）；测试经 MIRNA_PIXI_MANIFEST 共用代码树的环境。"""
    skip = set(_IGNORE(folder, names))
    if Path(folder) == PIXI_STATE:
        skip |= {"bin", "home", "cache"} & set(names)
    return skip


def make_project(tmp_path, samples, mode="auto", trim_mode="library_structure", extra_env="",
                 adapter="null", umi_length="null"):
    """复制版本代码树为临时工程，写入 project.env / samples.tsv / config.yaml。"""
    root = tmp_path / "project"
    shutil.copytree(TREE, root, ignore=ignore_tree)
    raw = tmp_path / "raw"
    raw.mkdir(exist_ok=True)
    lines = ["sample\tgroup\treplicate\tbatch\tfastq\tadapter_3p\tumi"]
    for i, (name, path) in enumerate(samples):
        link = raw / f"{name}.fq.gz"
        if not link.exists():
            shutil.copy(path, link)
        lines.append(f"{name}\tG{i % 2}\t{i // 2 + 1}\tUNKNOWN\t{link.name}\tUNKNOWN\tUNKNOWN")
    (root / "config/samples.tsv").write_text("\n".join(lines) + "\n")
    outdir = tmp_path / "runs" / "test_v2.2.0"
    (root / "config/project.env").write_text(
        f'MIRNA_RAW_DIR="{raw}"\nMIRNA_GENOME_FASTA="/nonexistent.fa"\nMIRNA_GENE_GFF3="/nonexistent.gff3"\n'
        f'MIRNA_TRIM_MODE="{trim_mode}"\nMIRNA_MIN_LENGTH=18\nMIRNA_MAX_LENGTH=26\nMIRNA_TRIM_CORES=1\n'
        f'MIRNA_THREADS=4\nMIRNA_MEMORY_GB=4\nMIRNA_OUTDIR="{outdir}"\n{extra_env}')
    yaml = (root / "config/config.yaml").read_text()
    head = yaml.split("# =====================================================================")[0]
    (root / "config/config.yaml").write_text(head + config_text(mode, adapter, umi_length))
    main=json.loads((root/'config/mainline.json').read_text());main.update(tree=str(root),version=root.name,status='release_candidate',do_not_start=[])
    for spec in main['modules'].values():spec['role']='authorized_candidate'
    (root/'config/mainline.json').write_text(json.dumps(main))
    return root, outdir


def run(cmd, root, env_extra=None, check=False):
    env = dict(os.environ)
    env.update(env_extra or {})
    result = subprocess.run(cmd, cwd=root, env=env, text=True, capture_output=True)
    if check and result.returncode:
        raise AssertionError(f"{cmd} 失败：\n{result.stdout}\n{result.stderr}")
    return result
