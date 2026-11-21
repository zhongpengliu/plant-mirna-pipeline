#!/usr/bin/env python3
"""09 上游契约：06/07 与集合 A 可配置，并核验哈希；拒绝写死当前树路径。"""
from __future__ import annotations

import hashlib
import sys
import tempfile
import unittest
from pathlib import Path

MODULE_LIB = Path(__file__).resolve().parents[1] / "lib"
sys.path.insert(0, str(MODULE_LIB))

from current_inputs import (  # noqa: E402
    InputContractError,
    load_input_contract,
    sha256_file,
    validate_prepare_contract,
)


def _write(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def _sha(path):
    return sha256_file(path)


class NineInputContractTests(unittest.TestCase):
    def _layout(self, tmp):
        tmp = Path(tmp)
        quant = tmp / "upstream" / "07" / "final"
        valid = tmp / "upstream" / "06" / "final"
        files = {
            quant / "mature.fa": ">q\nACGT\n",
            quant / "mature_counts.tsv": "mature_id\tx\n",
            quant / "mature_features.tsv": "mature_id\tsequence\tlength_nt\n",
            quant / "arm_map.tsv": "mature_id\tprecursor_id\tarm_id\trole\tsequence\n",
            valid / "mature.fa": ">v\nACGT\n",
            valid / "representatives.tsv": "final_name\tchrom\tstrand\n",
            valid / "other_arm.fa": ">o\nACGT\n",
        }
        members = _write(tmp / "upstream" / "setA_members.tsv", "feature_id\nA\n")
        features = _write(tmp / "upstream" / "setA_08_features.tsv", "feature_id\nA\n")
        v_done = _write(tmp / "upstream" / "06.complete.done", "2026-11-19\n")
        q_done = _write(tmp / "upstream" / "07.complete.done", "2026-11-19\n")
        written = {path: _write(path, text) for path, text in files.items()}
        cfg = tmp / "module" / "config" / "current_inputs.env"
        cfg.parent.mkdir(parents=True)
        lines = [
            "DIFFERENTIAL_ROUTES=from_03",
            "EIGHT_MAIN_SET=A_from03_pure_tier12",
            "EIGHT_FROM_03=%s" % (tmp / "eight"),
            "EXPECTED_MATURE_SEQUENCES=157",
            "QUANTIFICATION_DIR=%s" % quant,
            "VALIDATION_DIR=%s" % valid,
            "SETA_MEMBERS=%s" % members,
            "SETA_FEATURES=%s" % features,
            "TARGET_PREPARE=%s" % (tmp / "module" / "01_prepare_inputs" / "results"),
            "TARGET_INTEGRATE=%s" % (tmp / "module" / "03_integrate" / "results"),
            "QUANTIFICATION_MATURE_FA_SHA256=%s" % _sha(written[quant / "mature.fa"]),
            "QUANTIFICATION_MATURE_COUNTS_SHA256=%s" % _sha(written[quant / "mature_counts.tsv"]),
            "QUANTIFICATION_MATURE_FEATURES_SHA256=%s" % _sha(written[quant / "mature_features.tsv"]),
            "QUANTIFICATION_ARM_MAP_SHA256=%s" % _sha(written[quant / "arm_map.tsv"]),
            "VALIDATION_MATURE_FA_SHA256=%s" % _sha(written[valid / "mature.fa"]),
            "VALIDATION_REPRESENTATIVES_SHA256=%s" % _sha(written[valid / "representatives.tsv"]),
            "VALIDATION_OTHER_ARM_FA_SHA256=%s" % _sha(written[valid / "other_arm.fa"]),
            "SETA_MEMBERS_SHA256=%s" % _sha(members),
            "SETA_FEATURES_SHA256=%s" % _sha(features),
            "VALIDATION_COMPLETE=%s" % v_done,
            "QUANTIFICATION_COMPLETE=%s" % q_done,
            "VALIDATION_COMPLETE_SHA256=%s" % _sha(v_done),
            "QUANTIFICATION_COMPLETE_SHA256=%s" % _sha(q_done),
        ]
        cfg.write_text("\n".join(lines) + "\n")
        return tmp / "module", cfg, written[quant / "mature.fa"]

    def test_valid_hashes_and_absolute_upstream_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            module_dir, cfg, mature = self._layout(tmp)
            contract = load_input_contract(module_dir=module_dir, root=tmp, config_file=cfg)
            validate_prepare_contract(contract)
            self.assertTrue(contract.quantification.is_absolute() or contract.quantification.exists())
            self.assertEqual(contract.expected_mature, 157)
            self.assertTrue(mature.is_file())

    def test_hash_mismatch_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            module_dir, cfg, mature = self._layout(tmp)
            mature.write_text(">changed\nTTTT\n")
            contract = load_input_contract(module_dir=module_dir, root=tmp, config_file=cfg)
            with self.assertRaises(InputContractError) as ctx:
                validate_prepare_contract(contract)
            self.assertIn("哈希", str(ctx.exception))

    def test_missing_quantification_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            module_dir, cfg, _ = self._layout(tmp)
            text = cfg.read_text().replace(
                [line for line in cfg.read_text().splitlines() if line.startswith("QUANTIFICATION_DIR=")][0],
                "QUANTIFICATION_DIR=%s" % (Path(tmp) / "missing"),
            )
            cfg.write_text(text)
            contract = load_input_contract(module_dir=module_dir, root=tmp, config_file=cfg)
            with self.assertRaises(InputContractError):
                validate_prepare_contract(contract)


class NineEntrySourceTests(unittest.TestCase):
    def test_prepare_run_uses_contract_not_current_tree_hardcode(self):
        run = (Path(__file__).resolve().parents[1] / "01_prepare_inputs" / "run.sh").read_text()
        self.assertIn("lib/current_inputs.py", run)
        self.assertIn("QUANTIFICATION_DIR", run)
        self.assertIn("VALIDATION_DIR", run)
        self.assertNotIn("$project_dir/modules/07_quantification/results/final", run)
        self.assertNotIn("$project_dir/modules/06_validation/results/final", run)
        self.assertNotIn("/relase/v2.2.0/modules/_09_tier12_20261119/inputs/setA_members.tsv", run)

    def test_link_targets_does_not_hardcode_date_dir(self):
        text = (Path(__file__).resolve().parents[1] / "04_filter_differential" / "link_targets.py").read_text()
        self.assertIn("load_input_contract", text)
        self.assertNotIn("modules/_09_tier12_20261119", text)


if __name__ == "__main__":
    unittest.main()
