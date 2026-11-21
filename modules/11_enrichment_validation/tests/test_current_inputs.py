#!/usr/bin/env python3
"""11 输入契约：仅 from_03、157 条成熟序列，路径可配置，哈希必核验。"""
import hashlib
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
    load_input_contract,
    validate_input_contract,
)


def _sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        digest.update(handle.read())
    return digest.hexdigest()


def _write_fasta(path, count, prefix="seq"):
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = []
    for i in range(count):
        lines.append(">%s_%s" % (prefix, i))
        lines.append("ACGT")
    path.write_text("\n".join(lines) + "\n")
    return path


def _write_pairs(path, feature="m1", gene="g1", direction="UP"):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "feature_id\tgene_id\ttranscript_id\tdirection\tevidence_tier\n"
        "%s\t%s\ttx1\t%s\tprediction_only\n" % (feature, gene, direction)
    )
    return path


class InputContractTests(unittest.TestCase):
    def _layout(self, tmp, mature=157, transcripts=12, with_from_02=False, extra_comparison=False):
        tmp = Path(tmp)
        prepare = tmp / "accepted09" / "01_prepare_inputs" / "results"
        integrate = tmp / "accepted09" / "03_integrate" / "results"
        differential = tmp / "accepted09" / "04_filter_differential" / "results"
        _write_fasta(prepare / "sequences" / "mature.fa", mature)
        _write_fasta(prepare / "sequences" / "transcripts.fa", transcripts, "tx")
        _write_pairs(integrate / "final" / "target_pairs.tsv", gene="g1")
        (integrate / "complete.done").write_text("")
        hashes = {
            "MATURE_FA_SHA256": _sha256(prepare / "sequences" / "mature.fa"),
            "INTEGRATE_TARGET_PAIRS_SHA256": _sha256(integrate / "final" / "target_pairs.tsv"),
        }
        for comp, gene, direction in (("D_vs_L", "g1", "UP"), ("D_vs_M", "g2", "DOWN"), ("L_vs_M", "g3", "UP")):
            path = _write_pairs(differential / "from_03" / comp / "target_pairs.tsv", gene=gene, direction=direction)
            hashes["FROM03_%s_PAIRS_SHA256" % comp.upper()] = _sha256(path)
        (differential / "complete.done").write_text("")
        (differential / "sources.json").write_text("{}\n")
        (differential / "SUMMARY.tsv").write_text("route\tcomparison\nfrom_03\tD_vs_L\n")
        hashes["DIFFERENTIAL_SOURCES_SHA256"] = _sha256(differential / "sources.json")
        hashes["DIFFERENTIAL_SUMMARY_SHA256"] = _sha256(differential / "SUMMARY.tsv")
        if with_from_02:
            (differential / "from_02").mkdir(parents=True)
        if extra_comparison:
            _write_pairs(differential / "from_03" / "X_vs_Y" / "target_pairs.tsv")
        cfg = tmp / "module" / "config" / "current_inputs.env"
        cfg.parent.mkdir(parents=True)
        lines = [
            "TARGET_PREPARE=%s" % prepare,
            "TARGET_INTEGRATE=%s" % integrate,
            "TARGET_DIFFERENTIAL=%s" % differential,
            "DIFFERENTIAL_ROUTES=from_03",
            "EXPECTED_COMPARISONS=D_vs_L,D_vs_M,L_vs_M",
            "EXPECTED_MATURE_SEQUENCES=%s" % mature,
            "EXPECTED_TRANSCRIPTS=%s" % transcripts,
        ]
        for key, value in hashes.items():
            lines.append("%s=%s" % (key, value))
        cfg.write_text("\n".join(lines) + "\n")
        return tmp / "module", prepare, integrate, differential, cfg, hashes

    def test_valid_from_03_and_hashes(self):
        with tempfile.TemporaryDirectory() as tmp:
            module_dir, prepare, _, _, cfg, _ = self._layout(tmp)
            contract = load_input_contract(module_dir=module_dir, root=tmp, config_file=cfg)
            validate_input_contract(contract, transcript_count=12)
            self.assertEqual(contract.routes, ("from_03",))
            self.assertEqual(contract.expected_mature, 157)
            self.assertEqual(contract.prepare.resolve(), prepare.resolve())

    def test_rejects_from_02_in_config(self):
        with tempfile.TemporaryDirectory() as tmp:
            module_dir, _, _, _, cfg, _ = self._layout(tmp)
            cfg.write_text(cfg.read_text().replace("DIFFERENTIAL_ROUTES=from_03", "DIFFERENTIAL_ROUTES=from_02,from_03"))
            with self.assertRaises(InputContractError) as ctx:
                load_input_contract(module_dir=module_dir, root=tmp, config_file=cfg)
            self.assertIn("from_02", str(ctx.exception))

    def test_rejects_existing_from_02_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            module_dir, _, _, _, cfg, _ = self._layout(tmp, with_from_02=True)
            contract = load_input_contract(module_dir=module_dir, root=tmp, config_file=cfg)
            with self.assertRaises(InputContractError) as ctx:
                validate_input_contract(contract, transcript_count=12)
            self.assertIn("from_02", str(ctx.exception))

    def test_rejects_unexpected_comparison(self):
        with tempfile.TemporaryDirectory() as tmp:
            module_dir, _, _, _, cfg, _ = self._layout(tmp, extra_comparison=True)
            contract = load_input_contract(module_dir=module_dir, root=tmp, config_file=cfg)
            with self.assertRaises(InputContractError) as ctx:
                validate_input_contract(contract, transcript_count=12)
            self.assertIn("未契约比较", str(ctx.exception))

    def test_rejects_wrong_mature_count(self):
        with tempfile.TemporaryDirectory() as tmp:
            module_dir, _, _, _, cfg, _ = self._layout(tmp, mature=10)
            text = cfg.read_text().replace("EXPECTED_MATURE_SEQUENCES=10", "EXPECTED_MATURE_SEQUENCES=157")
            cfg.write_text(text)
            contract = load_input_contract(module_dir=module_dir, root=tmp, config_file=cfg)
            with self.assertRaises(InputContractError) as ctx:
                validate_input_contract(contract, transcript_count=12, check_hashes=False)
            self.assertIn("成熟序列", str(ctx.exception))

    def test_rejects_wrong_hash(self):
        with tempfile.TemporaryDirectory() as tmp:
            module_dir, _, _, _, cfg, _ = self._layout(tmp)
            text = cfg.read_text().replace(
                "MATURE_FA_SHA256=",
                "MATURE_FA_SHA256=" + "0" * 64 + "\n# old ",
            )
            # simpler: overwrite the hash line
            lines = []
            for line in cfg.read_text().splitlines():
                if line.startswith("MATURE_FA_SHA256="):
                    lines.append("MATURE_FA_SHA256=" + "ab" * 32)
                else:
                    lines.append(line)
            cfg.write_text("\n".join(lines) + "\n")
            contract = load_input_contract(module_dir=module_dir, root=tmp, config_file=cfg)
            with self.assertRaises(InputContractError) as ctx:
                validate_input_contract(contract, transcript_count=12)
            self.assertIn("哈希", str(ctx.exception))

    def test_missing_project_configuration_fails_closed(self):
        # No hidden private-site fallback may masquerade as generic configured input.
        with self.assertRaises(InputContractError):
            load_input_contract(config_file=Path('/nonexistent'),environ={})

    def test_arbitrary_comparison_name_with_required_hash(self):
        import shutil
        with tempfile.TemporaryDirectory() as tmp:
            module_dir,prepare,integrate,differential,cfg,hashes=self._layout(tmp)
            base=differential/'from_03';(base/'D_vs_L').rename(base/'X_vs_Y')
            shutil.rmtree(base/'D_vs_M');shutil.rmtree(base/'L_vs_M')
            text=cfg.read_text().replace('EXPECTED_COMPARISONS=D_vs_L,D_vs_M,L_vs_M','EXPECTED_COMPARISONS=X_vs_Y')
            text='\n'.join(l for l in text.splitlines() if not l.startswith(('FROM03_D_VS_M_','FROM03_L_VS_M_'))).replace('FROM03_D_VS_L_','FROM03_X_VS_Y_')+'\n';cfg.write_text(text)
            contract=load_input_contract(module_dir=module_dir,root=tmp,config_file=cfg)
            validate_input_contract(contract,transcript_count=12)
            cfg.write_text('\n'.join(l for l in text.splitlines() if not l.startswith('FROM03_X_VS_Y_'))+'\n')
            with self.assertRaises(InputContractError):validate_input_contract(load_input_contract(module_dir=module_dir,root=tmp,config_file=cfg),transcript_count=12)

    def test_env_override_and_fail_fast_missing_dir(self):
        with tempfile.TemporaryDirectory() as tmp:
            module_dir, _, _, _, cfg, _ = self._layout(tmp)
            missing = Path(tmp) / "missing_prepare"
            environ = {"MIRNA_11_TARGET_PREPARE": str(missing)}
            contract = load_input_contract(
                module_dir=module_dir, root=tmp, config_file=cfg, environ=environ
            )
            with self.assertRaises(InputContractError):
                validate_input_contract(contract, transcript_count=12, check_hashes=False)


if __name__ == "__main__":
    unittest.main()
