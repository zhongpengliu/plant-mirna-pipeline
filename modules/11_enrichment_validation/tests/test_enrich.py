#!/usr/bin/env python3
"""11 enrich.py：只处理契约路线，写入本树 results，不去空的官方 09。"""
import csv
import hashlib
import sys
import tempfile
import unittest
from pathlib import Path

MODULE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(MODULE / "lib"))

import enrich  # noqa: E402
from current_inputs import InputContractError  # noqa: E402


def _sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        digest.update(handle.read())
    return digest.hexdigest()


def _write_fasta(path, count, prefix="seq"):
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["%s\nACGT" % (">%s_%s" % (prefix, i)) for i in range(count)]
    path.write_text("\n".join(lines) + "\n")


def _pairs(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            ["feature_id", "gene_id", "transcript_id", "direction", "evidence_tier"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def _layout(tmp):
    tmp = Path(tmp)
    root = tmp / "tree"
    prepare = tmp / "accepted09" / "01_prepare_inputs" / "results"
    integrate = tmp / "accepted09" / "03_integrate" / "results"
    differential = tmp / "accepted09" / "04_filter_differential" / "results"
    _write_fasta(prepare / "sequences" / "mature.fa", 157)
    _write_fasta(prepare / "sequences" / "transcripts.fa", 8, "tx")
    _pairs(integrate / "final" / "target_pairs.tsv", [
        dict(feature_id="m1", gene_id="g1", transcript_id="t1", direction="", evidence_tier="prediction_only"),
        dict(feature_id="m2", gene_id="g2", transcript_id="t2", direction="", evidence_tier="prediction_only"),
        dict(feature_id="m3", gene_id="g3", transcript_id="t3", direction="", evidence_tier="prediction_only"),
    ])
    (integrate / "complete.done").write_text("")
    _pairs(differential / "from_03" / "D_vs_L" / "target_pairs.tsv", [
        dict(feature_id="m1", gene_id="g1", transcript_id="t1", direction="UP", evidence_tier="prediction_only"),
        dict(feature_id="m1", gene_id="g1", transcript_id="t1b", direction="UP", evidence_tier="prediction_only"),
    ])
    _pairs(differential / "from_03" / "D_vs_M" / "target_pairs.tsv", [
        dict(feature_id="m2", gene_id="g2", transcript_id="t2", direction="DOWN", evidence_tier="prediction_only"),
    ])
    _pairs(differential / "from_03" / "L_vs_M" / "target_pairs.tsv", [
        dict(feature_id="m3", gene_id="g3", transcript_id="t3", direction="UP", evidence_tier="prediction_only"),
    ])
    (differential / "complete.done").write_text("")
    (differential / "sources.json").write_text("{}\n")
    (differential / "SUMMARY.tsv").write_text("route\tcomparison\nfrom_03\tD_vs_L\n")
    cfg = root / "modules" / "11_enrichment_validation" / "config" / "current_inputs.env"
    cfg.parent.mkdir(parents=True)
    lines = [
        "TARGET_PREPARE=%s" % prepare,
        "TARGET_INTEGRATE=%s" % integrate,
        "TARGET_DIFFERENTIAL=%s" % differential,
        "DIFFERENTIAL_ROUTES=from_03",
        "EXPECTED_COMPARISONS=D_vs_L,D_vs_M,L_vs_M",
        "EXPECTED_MATURE_SEQUENCES=157",
        "EXPECTED_TRANSCRIPTS=8",
        "MATURE_FA_SHA256=%s" % _sha256(prepare / "sequences" / "mature.fa"),
        "INTEGRATE_TARGET_PAIRS_SHA256=%s" % _sha256(integrate / "final" / "target_pairs.tsv"),
        "DIFFERENTIAL_SOURCES_SHA256=%s" % _sha256(differential / "sources.json"),
        "DIFFERENTIAL_SUMMARY_SHA256=%s" % _sha256(differential / "SUMMARY.tsv"),
        "FROM03_D_VS_L_PAIRS_SHA256=%s" % _sha256(differential / "from_03" / "D_vs_L" / "target_pairs.tsv"),
        "FROM03_D_VS_M_PAIRS_SHA256=%s" % _sha256(differential / "from_03" / "D_vs_M" / "target_pairs.tsv"),
        "FROM03_L_VS_M_PAIRS_SHA256=%s" % _sha256(differential / "from_03" / "L_vs_M" / "target_pairs.tsv"),
    ]
    cfg.write_text("\n".join(lines) + "\n")
    (root / "modules" / "11_enrichment_validation").mkdir(parents=True, exist_ok=True)
    return root, cfg, prepare, integrate, differential


class EnrichTests(unittest.TestCase):
    def test_writes_gene_dedup_sets_without_term2gene(self):
        with tempfile.TemporaryDirectory() as tmp:
            root, cfg, *_ = _layout(tmp)
            rc = enrich.main(["--root", str(root), "--module-dir", str(root / "modules/11_enrichment_validation"), "--config", str(cfg)])
            self.assertEqual(rc, 0)
            out = root / "modules/11_enrichment_validation/results"
            self.assertTrue((out / "complete.done").is_file())
            self.assertTrue((out / "sources.json").is_file())
            fg = (out / "from_03" / "D_vs_L" / "foreground_all.txt").read_text().splitlines()
            self.assertEqual(fg, ["g1"])  # two transcripts of g1 collapsed
            self.assertFalse((out / "from_03" / "D_vs_L" / "enrichment_all.tsv").exists())
            summary = (out / "SUMMARY.tsv").read_text()
            self.assertIn("NO_TERM2GENE", summary)
            self.assertIn("from_03", summary)
            self.assertNotIn("from_02", summary)

    def test_term2gene_enrichment(self):
        with tempfile.TemporaryDirectory() as tmp:
            root, cfg, *_ = _layout(tmp)
            term = Path(tmp) / "term2gene.tsv"
            # one term covering all three genes so min_size=3 is met
            term.write_text("GO:1\tg1\tfoo\nGO:1\tg2\tfoo\nGO:1\tg3\tfoo\n")
            rc = enrich.main([
                "--root", str(root),
                "--module-dir", str(root / "modules/11_enrichment_validation"),
                "--config", str(cfg),
                "--term2gene", str(term),
            ])
            self.assertEqual(rc, 0)
            table = root / "modules/11_enrichment_validation/results/from_03/D_vs_L/enrichment_all.tsv"
            self.assertTrue(table.is_file())
            with table.open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(rows[0]["term_id"], "GO:1")
            self.assertEqual(rows[0]["foreground_hits"], "1")

    def test_refuses_empty_in_tree_09_without_contract(self):
        with tempfile.TemporaryDirectory() as tmp:
            root, cfg, *_ = _layout(tmp)
            empty_cfg = Path(tmp) / "bad.env"
            empty_09 = root / "modules" / "09_target_prediction"
            (empty_09 / "04_filter_differential").mkdir(parents=True)
            empty_cfg.write_text(
                "TARGET_PREPARE=%s\nTARGET_INTEGRATE=%s\nTARGET_DIFFERENTIAL=%s\n"
                "DIFFERENTIAL_ROUTES=from_03\nEXPECTED_COMPARISONS=D_vs_L,D_vs_M,L_vs_M\n"
                "EXPECTED_MATURE_SEQUENCES=157\nEXPECTED_TRANSCRIPTS=8\n"
                % (
                    empty_09 / "01_prepare_inputs" / "results",
                    empty_09 / "03_integrate" / "results",
                    empty_09 / "04_filter_differential" / "results",
                )
            )
            with self.assertRaises(SystemExit) as ctx:
                enrich.main([
                    "--root", str(root),
                    "--module-dir", str(root / "modules/11_enrichment_validation"),
                    "--config", str(empty_cfg),
                ])
            self.assertIn("输入契约核验失败", str(ctx.exception))


if __name__ == "__main__":
    unittest.main()
