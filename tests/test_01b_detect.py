"""01b 建库结构检测：单一类型判定、冲突必须失败、手动覆盖、插件机制与 json 格式。"""
import json
import subprocess
import sys

import pytest

from conftest import TREE, config_text
import detect
import pipeline_config

EXPECTED = {"plain": "plain", "plain_trimmed": "plain", "umi_in_header": "umi_in_header",
            "qiaseq_umi": "qiaseq_umi", "random_4n": "random_4n", "cats": "cats"}
REQUIRED_KEYS = {"schema_version", "module", "pipeline_version", "generated_at", "config_mode",
                 "library_structure", "manual_override", "decision", "structure", "detection", "samples"}


def cfg(tmp_path, **kw):
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / "config.yaml"
    path.write_text(config_text(**kw))
    return path, pipeline_config.load_config(path)


def run_detect(tmp_path, samples, **kw):
    path, config = cfg(tmp_path, **kw)
    rows = [{"sample": n, "fastq": str(p)} for n, p in samples]
    return detect.run(rows, config, tmp_path / "out", path)


@pytest.mark.parametrize("kind", sorted(EXPECTED))
def test_single_type_called(tmp_path, fastqs, kind):
    code, result = run_detect(tmp_path, [("S1", fastqs[(kind, 1)]), ("S2", fastqs[(kind, 2)])])
    assert code == 0, result["decision"]
    assert result["library_structure"] == EXPECTED[kind]
    assert result["decision"]["status"] == "auto_consensus"
    assert result["manual_override"] is False
    assert all(s["call"] == EXPECTED[kind] and s["call_status"] == "called" for s in result["samples"])
    data = json.loads((tmp_path / "out/library_structure.json").read_text())
    assert REQUIRED_KEYS <= set(data)
    assert (tmp_path / "out/complete.done").exists()
    assert not (tmp_path / "out/library_structure.failed.json").exists()


def test_structure_parameters(tmp_path, fastqs):
    _, q = run_detect(tmp_path / "q", [("S1", fastqs[("qiaseq_umi", 1)])])
    assert q["structure"]["umi"] == {"present": True, "location": "read_3p_after_adapter", "length": 12,
                                     "extract": True, "deduplicate": True}
    assert q["structure"]["adapter_3p"] == "AACTGTAGGCACCATCAAT"
    assert q["structure"]["mirtrace_protocol"] == "qiaseq"
    _, h = run_detect(tmp_path / "h", [("S1", fastqs[("umi_in_header", 1)])])
    assert h["structure"]["umi"]["location"] == "read_header" and h["structure"]["umi"]["length"] == 12
    assert h["structure"]["umi"]["extract"] is False
    assert h["samples"][0]["superseded"] == ["plain"]
    _, r = run_detect(tmp_path / "r", [("S1", fastqs[("random_4n", 1)])])
    assert (r["structure"]["trim_5p"], r["structure"]["trim_3p_after_adapter"]) == (4, 4)
    assert r["structure"]["adapter_3p"] == "TGGAATTCTCGGGTGCCAAGG"
    _, c = run_detect(tmp_path / "c", [("S1", fastqs[("cats", 1)])])
    assert c["structure"]["poly_a"] is True and c["structure"]["trim_5p"] == 3
    _, t = run_detect(tmp_path / "t", [("S1", fastqs[("plain_trimmed", 1)])])
    assert t["structure"]["adapter_trimmed"] is True and t["samples"][0]["adapter_trimmed"] is True
    # 每个样本都带全部检测器的分数与证据
    for res in (q, h, r, c, t):
        s = res["samples"][0]
        assert set(s["scores"]) == set(EXPECTED.values()) and set(s["evidence"]) == set(s["scores"])


def test_conflict_in_auto_fails(tmp_path, fastqs):
    out = tmp_path / "out"
    out.mkdir()
    (out / "library_structure.json").write_text("{}")   # 旧结果必须被清除
    (out / "complete.done").write_text("old")
    code, result = run_detect(tmp_path, [("A", fastqs[("plain", 1)]), ("B", fastqs[("random_4n", 1)])])
    assert code == 3
    assert result["decision"]["status"] == "failed" and result["library_structure"] is None
    assert any("不一致" in e for e in result["decision"]["errors"])
    assert not (out / "library_structure.json").exists() and not (out / "complete.done").exists()
    failed = json.loads((out / "library_structure.failed.json").read_text())
    assert {s["call"] for s in failed["samples"]} == {"plain", "random_4n"}
    assert (out / "library_structure_summary.tsv").read_text().count("\n") == 3


def test_insufficient_reads_fail(tmp_path, fastqs):
    code, result = run_detect(tmp_path, [("A", fastqs[("plain", 1)]), ("small", fastqs[("plain_small", 1)])])
    assert code == 3
    assert next(s for s in result["samples"] if s["sample"] == "small")["call_status"] == "insufficient"


def test_ambiguous_sample_fails(tmp_path, fastqs):
    """两个互不取代的检测器同时命中且分差 < min_margin → ambiguous（不悄悄选一个）。"""
    _, config = cfg(tmp_path)
    settings = detect.detection_settings(config)
    detectors = detect.available_detectors()

    class NoSupersede:   # umi_in_header 去掉“优先于 plain”的声明
        NAME = "umi_in_header"
        DESCRIPTION = detectors["umi_in_header"].DESCRIPTION
        DEFAULTS = detectors["umi_in_header"].DEFAULTS
        STRUCTURE = detectors["umi_in_header"].STRUCTURE
        SUPERSEDES = ()
        detect = staticmethod(detectors["umi_in_header"].detect)

    detectors = dict(detectors, umi_in_header=NoSupersede)
    headers, seqs = detect.sample_fastq(fastqs[("umi_in_header", 1)], 20000)
    record = detect.evaluate_sample("A", "x", headers, seqs, detectors, settings)
    assert record["call_status"] == "ambiguous" and record["call"] is None
    assert "min_margin" in record["reason"]


def test_manual_override_passes_with_warning(tmp_path, fastqs):
    code, result = run_detect(tmp_path, [("A", fastqs[("random_4n", 1)]), ("B", fastqs[("plain", 1)])],
                              mode="plain")
    assert code == 0
    assert result["library_structure"] == "plain" and result["manual_override"] is True
    assert result["decision"]["status"] == "manual_override"
    assert any("A=random_4n" in w for w in result["decision"]["warnings"])
    # 证据仍然写入
    assert result["samples"][0]["scores"]["random_4n"] == 1.0
    assert (tmp_path / "out/library_structure.json").exists()


def test_manual_params(tmp_path, fastqs):
    code, result = run_detect(tmp_path, [("A", fastqs[("plain", 1)])], mode="qiaseq_umi",
                              adapter="AACTGTAGGCACCATCAATGG", umi_length=10)
    assert code == 0
    assert result["structure"]["adapter_3p"] == "AACTGTAGGCACCATCAATGG"
    assert result["structure"]["umi"]["length"] == 10


def test_auto_ignores_manual_params_with_warning(tmp_path, fastqs):
    code, result = run_detect(tmp_path, [("A", fastqs[("plain", 1)])], adapter="ACGTACGTACGT")
    assert code == 0 and any("被忽略" in w for w in result["decision"]["warnings"])


def test_invalid_manual_type(tmp_path, fastqs):
    with pytest.raises(detect.DetectionError):
        run_detect(tmp_path, [("A", fastqs[("plain", 1)])], mode="truseq")


def test_plugin_loading(tmp_path):
    (tmp_path / "_common.py").write_text("")
    (tmp_path / "mykit.py").write_text(
        "NAME='mykit'\nDESCRIPTION='x'\nDEFAULTS={}\nSTRUCTURE={'umi': {'present': False}}\n"
        "def detect(sample, params):\n    return {'score': 0.0, 'evidence': {}, 'structure': {}}\n")
    found = detect.available_detectors(tmp_path)
    assert list(found) == ["mykit"]
    (tmp_path / "bad.py").write_text("NAME='other'\nDESCRIPTION=''\nDEFAULTS={}\nSTRUCTURE={}\n"
                                     "def detect(s, p):\n    pass\n")
    with pytest.raises(detect.DetectionError):
        detect.available_detectors(tmp_path)


def test_builtin_plugins_present():
    assert set(detect.available_detectors()) == set(EXPECTED.values())


def test_cli_exit_codes(tmp_path, fastqs):
    path, _ = cfg(tmp_path)
    ok = subprocess.run([sys.executable, str(TREE / "modules/01b_library_structure/lib/detect.py"), "--config", str(path),
                         "--sample", f"A={fastqs[('cats', 1)]}", "--outdir", str(tmp_path / "o1")],
                        capture_output=True, text=True)
    assert ok.returncode == 0, ok.stderr
    bad = subprocess.run([sys.executable, str(TREE / "modules/01b_library_structure/lib/detect.py"), "--config", str(path),
                          "--sample", f"A={fastqs[('cats', 1)]}", "--sample", f"B={fastqs[('plain', 1)]}",
                          "--outdir", str(tmp_path / "o2")], capture_output=True, text=True)
    assert bad.returncode == 3 and "停止" in bad.stderr


def test_fastq_validation(tmp_path):
    bad = tmp_path / "bad.fq"
    bad.write_text("@r1\nACGT\n+\nII\n")
    with pytest.raises(detect.DetectionError):
        detect.sample_fastq(bad, 10)


# ---- 配置读取 ----
def test_pipeline_config_parser(tmp_path):
    cfgfile = TREE / "config/config.yaml"
    config = pipeline_config.load_config(cfgfile)
    assert config["library_structure"] == "auto"
    assert config["library_detection"]["sample_reads"] == 300000
    assert config["mirtrace"]["enabled"] is True
    assert pipeline_config.check(config) == []
    config["degradome"]["skip_if_missing"] = True
    config["library_structure"] = "foo"
    errors = pipeline_config.check(config)
    assert any("degradome" in e for e in errors) and any("library_structure" in e for e in errors)
    bad = tmp_path / "bad.yaml"
    bad.write_text("a:\n  - x\n")
    with pytest.raises(ValueError):
        pipeline_config.load_config(bad)


def test_discovery_resource_parser_ignores_new_sections():
    """04 的资源解析器必须忽略 v2.2.0 新增段落，资源值保持不变。"""
    import importlib.util
    spec = importlib.util.spec_from_file_location("discovery", TREE / "modules/04_discovery/lib/discovery.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    res = module.library_resource_settings(TREE)
    assert res["miRador"] == {"parallel_libraries": 4, "bowtie_threads_per_library": 16}
    assert res["sRNAminer"] == {"threads": 64, "parallel_libraries": 9}
    assert set(res) == {"ShortStack", "miRador", "miRDeep-P2", "sRNAminer"}
