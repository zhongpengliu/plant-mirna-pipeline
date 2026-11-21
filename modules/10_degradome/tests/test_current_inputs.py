#!/usr/bin/env python3
"""输入契约：仅 from_03、157 条成熟序列，路径可配置，不用日期后缀当身份。"""
import sys
import tempfile
import unittest
from pathlib import Path

MODULE_LIB = Path(__file__).resolve().parents[1] / "lib"
sys.path.insert(0, str(MODULE_LIB))

from current_inputs import (  # noqa: E402
    DEFAULT_MATURE,
    DEFAULT_TRANSCRIPTS,
    InputContractError,
    digest_for_configured_path,
    load_input_contract,
    validate_input_contract,
)


def _write_fasta(path, count, prefix="seq"):
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = []
    for i in range(count):
        lines.append(">%s_%s" % (prefix, i))
        lines.append("ACGT")
    path.write_text("\n".join(lines) + "\n")
    return path


class InputContractTests(unittest.TestCase):
    def _layout(self, tmp, mature=157, transcripts=12, with_from_02=False):
        tmp = Path(tmp)
        prepare = tmp / "09" / "01_prepare_inputs" / "results"
        integrate = tmp / "09" / "03_integrate" / "results"
        differential = tmp / "09" / "04_filter_differential" / "results"
        _write_fasta(prepare / "sequences" / "mature.fa", mature)
        _write_fasta(prepare / "sequences" / "transcripts.fa", transcripts, "tx")
        (integrate / "final").mkdir(parents=True)
        (differential / "from_03" / "D_vs_L").mkdir(parents=True)
        if with_from_02:
            (differential / "from_02").mkdir(parents=True)
        cfg = tmp / "module" / "config" / "current_inputs.env"
        cfg.parent.mkdir(parents=True)
        cfg.write_text(
            "TARGET_PREPARE=%s\nTARGET_INTEGRATE=%s\nTARGET_DIFFERENTIAL=%s\n"
            "DIFFERENTIAL_ROUTES=from_03\nEXPECTED_MATURE_SEQUENCES=%s\n"
            "EXPECTED_TRANSCRIPTS=%s\n"
            % (prepare, integrate, differential, mature, transcripts)
        )
        return tmp / "module", prepare, integrate, differential, cfg

    def test_valid_from_03_and_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            module_dir, prepare, _, _, cfg = self._layout(tmp)
            contract = load_input_contract(module_dir=module_dir, root=tmp, config_file=cfg)
            validate_input_contract(contract, transcript_count=12)
            self.assertEqual(contract.routes, ("from_03",))
            self.assertEqual(contract.expected_mature, 157)
            self.assertEqual(contract.prepare, prepare.resolve() if prepare.exists() else prepare)

    def test_rejects_from_02_in_config(self):
        with tempfile.TemporaryDirectory() as tmp:
            module_dir, _, _, _, cfg = self._layout(tmp)
            cfg.write_text(cfg.read_text().replace("DIFFERENTIAL_ROUTES=from_03", "DIFFERENTIAL_ROUTES=from_02,from_03"))
            with self.assertRaises(InputContractError) as ctx:
                load_input_contract(module_dir=module_dir, root=tmp, config_file=cfg)
            self.assertIn("from_02", str(ctx.exception))

    def test_rejects_existing_from_02_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            module_dir, _, _, _, cfg = self._layout(tmp, with_from_02=True)
            contract = load_input_contract(module_dir=module_dir, root=tmp, config_file=cfg)
            with self.assertRaises(InputContractError) as ctx:
                validate_input_contract(contract, transcript_count=12)
            self.assertIn("from_02", str(ctx.exception))

    def test_rejects_wrong_mature_count(self):
        with tempfile.TemporaryDirectory() as tmp:
            module_dir, _, _, _, cfg = self._layout(tmp, mature=10)
            cfg.write_text(cfg.read_text().replace(
                "EXPECTED_MATURE_SEQUENCES=10", "EXPECTED_MATURE_SEQUENCES=157"))
            contract = load_input_contract(module_dir=module_dir, root=tmp, config_file=cfg)
            with self.assertRaises(InputContractError) as ctx:
                validate_input_contract(contract, transcript_count=12)
            self.assertIn("成熟序列", str(ctx.exception))

    def test_defaults_keep_accepted_identity(self):
        self.assertEqual(DEFAULT_MATURE, 157)
        self.assertEqual(DEFAULT_TRANSCRIPTS, 91978)
        contract = load_input_contract(config_file=Path("/nonexistent"), environ={})
        self.assertTrue(str(contract.prepare).endswith("modules/_09_tier12_20261119/01_prepare_inputs/results"))
        self.assertEqual(contract.routes, ("from_03",))

    def test_digest_uses_configured_path_not_suffix_rule(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            configured = tmp / "modules" / "other_name" / "01_prepare_inputs" / "results" / "sequences" / "mature.fa"
            configured.parent.mkdir(parents=True)
            configured.write_text(">a\nACGT\n")
            digest = "abc123"
            hashes = {str(configured): digest}
            self.assertEqual(digest_for_configured_path(hashes, configured), digest)
            # 日期后缀规则不应成为必要条件
            self.assertFalse("/_09_tier12_20261119/" in str(configured))

    def test_env_override_and_fail_fast_missing_dir(self):
        with tempfile.TemporaryDirectory() as tmp:
            module_dir, prepare, integrate, differential, cfg = self._layout(tmp)
            missing = Path(tmp) / "missing_prepare"
            environ = {"MIRNA_10_TARGET_PREPARE": str(missing)}
            contract = load_input_contract(
                module_dir=module_dir, root=tmp, config_file=cfg, environ=environ
            )
            with self.assertRaises(InputContractError):
                validate_input_contract(contract, transcript_count=12)


if __name__ == "__main__":
    unittest.main()
