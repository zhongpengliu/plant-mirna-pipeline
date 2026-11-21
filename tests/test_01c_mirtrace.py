"""01c miRTrace：参数校验、输入准备、汇总（无需外部软件）+ 端到端（需要 mirna-qc 中的 mirtrace）。"""
import csv
import gzip
import json
import os
import sys

import pytest

from conftest import TREE, make_project, run
import pipeline_config
from test_02_branches import has_tool, tool_env

sys.path.insert(0, str(TREE / "modules/01c_mirtrace/lib"))
import mirtrace  # noqa: E402

DIRECT = {"MIRNA_ENV_BACKEND": "direct"}
STEP = "modules/01c_mirtrace/steps/01_mirtrace.sh"
LIB = "modules/01c_mirtrace/lib/mirtrace.py"


def enable(root, heap=2000, species="osa"):
    cfg = root / "config/config.yaml"
    cfg.write_text(cfg.read_text().replace(
        "mirtrace:\n  enabled: false",
        f"mirtrace:\n  enabled: true\n  species: {species}\n  expected_clade: monocots\n  heap_mb: {heap}"))


def with_quality(src, dst):
    """合成 FASTQ 质量全为 I，miRTrace 无法判断 PHRED 偏移；首位改为 #（只可能是 Phred+33）。"""
    with gzip.open(src, "rt") as fin, gzip.open(dst, "wt") as fout:
        for i, line in enumerate(fin):
            fout.write("#" + line[1:] if i % 4 == 3 else line)
    return dst


def project(tmp_path, fastqs, kind, n=2):
    root, outdir = make_project(tmp_path, [(f"S{i}", with_quality(fastqs[(kind, i)], tmp_path / f"{kind}_{i}.fq.gz"))
                                           for i in range(1, n + 1)])
    enable(root)
    return root, outdir


# ---------------- 无外部软件 ----------------
def test_settings_validation():
    ok = pipeline_config.load_config(TREE / "config/config.yaml")
    assert pipeline_config.mirtrace_settings(ok)["species"] == "osa"
    for bad in ({"enabled": "yes"}, {"heap_mb": 500}, {"expected_clade": "plants"}, {"species": None},
                {"species": "Oryza sativa"}, {"custom_db_folder": "rel/db"}):
        with pytest.raises(ValueError):
            pipeline_config.mirtrace_settings({"mirtrace": {"species": "osa", **bad}})
    assert pipeline_config.mirtrace_settings({"mirtrace": {"enabled": False, "species": None}})["enabled"] is False
    assert "mirtrace" not in " ".join(pipeline_config.PLANNED_SWITCHES)


@pytest.mark.parametrize("kind,protocol,adapter", [("plain", "illumina", "TGGAATTCTCGGGTGCCAAGG"),
                                                    ("random_4n", "nextflex", "TGGAATTCTCGGGTGCCAAGG"),
                                                    ("qiaseq_umi", "qiaseq", "AACTGTAGGCACCATCAAT"),
                                                    ("cats", "cats", None)])
def test_prepare_takes_protocol_and_adapter_from_01b(tmp_path, fastqs, kind, protocol, adapter):
    root, outdir = project(tmp_path, fastqs, kind)
    assert run(["bash", "modules/01b_library_structure/steps/01_detect.sh"], root, DIRECT).returncode == 0
    out = outdir / "01c_mirtrace"
    res = run(["python3", LIB, "prepare", str(out)], root, DIRECT, check=True)
    assert res.stdout.rstrip("\n").split("\t") == [protocol, "osa", "2000", ""]
    rows = list(csv.reader((out / "mirtrace_config.csv").open()))
    assert [r[1] for r in rows] == ["S1", "S2"] and all(os.path.isabs(r[0]) for r in rows)
    # cats：miRTrace 不允许接头列（-p cats 固定 polyA）
    assert all(r[2:] == ([adapter] if adapter else []) for r in rows)


def test_step_requires_01b(tmp_path, fastqs):
    root, _ = project(tmp_path, fastqs, "plain")
    res = run(["bash", STEP], root, DIRECT)
    assert res.returncode != 0 and "01b" in res.stdout + res.stderr


def fake_result(name, clades):
    stats = {"allSeqsCount": 1000, "statsQC": [10, 20, 70, 100, 800], "statsRNAType": [400, 200, 100, 0, 100],
             "statsLength": [0] * 21 + [600, 100, 0, 300] + [0] * 26, "statsClades": clades,
             "statsComplexityReadDepth": [0, 5, 37], "qcAnalysisFlags": {"phred": "ok", "rnatype": "50.0% of reads are miRNAs.",
                                                                     "contamination": "unknown"}}
    return {"verbosename": name, "displayOrder": 0, "stats": stats}


def test_summarize(tmp_path, fastqs):
    root, outdir = project(tmp_path, fastqs, "plain")
    out = outdir / "01c_mirtrace/mirtrace"
    out.mkdir(parents=True)
    clades = list(pipeline_config.MIRTRACE_CLADES)
    counts = [0] * 14
    counts[clades.index("monocots")], counts[clades.index("dicots")] = 90, 10
    (out / "mirtrace-results.json").write_text(json.dumps(
        {"cladeIdentifiers": clades, "results": [fake_result("S1", counts)], "warnings": []}))
    res = run(["python3", LIB, "summarize", str(out.parent)], root, DIRECT, check=True)
    row = next(csv.DictReader((out.parent / "mirtrace_summary.tsv").open(), delimiter="\t"))
    assert row["sample"] == "S1" and row["passed_pct"] == "80.00" and row["adapter_not_detected_pct"] == "10.00"
    assert row["length_peak_nt"] == "21" and row["mirna_pct"] == "50.00" and row["rrna_pct"] == "25.00"
    assert row["mirna_hairpins"] == "2" and row["clade_reads"] == "monocots=90;dicots=10"
    assert row["unexpected_clade_pct"] == "10.00" and row["flags"] == "rnatype: 50.0% of reads are miRNAs."
    assert "S1" in res.stdout


def test_forward_dispatcher_replaces_retired_pipeline(tmp_path, fastqs):
    root,_=project(tmp_path,fastqs,'plain')
    seq=run([sys.executable,'scripts/workflow.py','plan'],root,DIRECT,check=True).stdout
    assert seq.index('01b_library_structure') < seq.index('01c_mirtrace') < seq.index('02_trim_clean') < seq.index('07_quantification')
    retired=run(['bash','run_pipeline.sh','--dry-run'],root,DIRECT)
    assert retired.returncode==2 and 'workflow.sh' in retired.stderr
    config=json.loads((root/'modules/01c_mirtrace/config/lineage_inputs.json').read_text())
    assert 'posterior' not in config and all('clean' not in x for x in config['samples'])
    assert '--lineage-impact' not in (root/'modules/01c_mirtrace/run.slurm').read_text()
    assert '--lineage-impact' in (root/'modules/07_quantification/run.slurm').read_text()


# ---------------- 端到端（需要 mirtrace） ----------------
def test_01c_end_to_end(tmp_path, fastqs):
    env = tool_env()
    if not has_tool(env, "mirtrace"):
        pytest.skip("mirna-qc 中没有 mirtrace")
    root, outdir = project(tmp_path, fastqs, "plain")
    env = {**env, "SLURM_CPUS_PER_TASK": "2"}
    assert run(["bash", "modules/01b_library_structure/steps/01_detect.sh"], root, env).returncode == 0
    res = run(["bash", STEP], root, env)
    assert res.returncode == 0, res.stdout + res.stderr
    out = outdir / "01c_mirtrace"
    assert (out / "mirtrace/mirtrace-report.html").stat().st_size > 0
    rows = list(csv.DictReader((out / "mirtrace_summary.tsv").open(), delimiter="\t"))
    assert [r["sample"] for r in rows] == ["S1", "S2"]
    for r in rows:   # 合成插入片段 20–24 nt，接头可识别：几乎全部通过、峰在 21 nt
        assert r["reads"] == "20000" and float(r["passed_pct"]) > 95 and r["length_peak_nt"] == "21"
    assert not (root / "modules/01c_mirtrace/results").exists()   # 设了 MIRNA_OUTDIR 时不写代码树
    cfg = root / "config/config.yaml"
    cfg.write_text(cfg.read_text().replace("species: osa", "species: xyz"))   # 不在自带库中：停止，不擅自换种
    res = run(["bash", STEP], root, env)
    assert res.returncode != 0 and "list-species" in res.stdout + res.stderr


def test_explicit_denominators_and_missing_uniques():
    st = dict(allSeqsCount=10000, statsQC=[0,0,0,0,9000], statsRNAType=[10,20,0,0,70],
              statsLength=[0,1], statsClades=[90,10], qcAnalysisFlags={'rnatype':'low miRNA'},
              statsComplexityReadDepth=[0])
    row = mirtrace.summarize_sample({'verbosename':'s','stats':st}, ['monocots','fish'], 'monocots')
    assert row['unexpected_clade_reads'] == 10
    assert row['unexpected_clade_pct_all_input'] == '0.100000'
    assert row['unexpected_clade_pct_clade_informative'] == '10.000000' and row['unexpected_clade_pct'] == '10.00'
    assert row['unique_qc_passed_sequences'] == 'NA'
    assert row['mirna_pct'] == '10.00' and row['mirna_pct_all_input'] == '0.100000'
    assert row['flags'] == 'rnatype: low miRNA'
    st['statsClades']=[0,0]
    assert mirtrace.summarize_sample({'verbosename':'s','stats':st},['monocots','fish'],'monocots')['unexpected_clade_pct_clade_informative']=='NA'

def test_list_species_uses_bounded_java_heap_not_vendor_wrapper():
    text = (TREE / "modules/01c_mirtrace/steps/01_mirtrace.sh").read_text()
    assert "run_mirtrace" in text
    assert "-Xms" in text and "-Xmx" in text
    assert "MIRTRACE_LIST_SPECIES_HEAP_MB:-512" in text
    # The vendor wrapper (half of host RAM) must not be used for catalog or QC.
    assert "mirna_env mirna-qc mirtrace --list-species" not in text
    assert "mirna_env mirna-qc mirtrace " not in text

