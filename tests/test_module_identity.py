#!/usr/bin/env python3
"""版本感知模块入口：正式版目录可运行，改名而不更新契约则拒绝。"""
from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from module_identity import ModuleIdentityError, validate_module_entry  # noqa: E402


def _tree(root, version, status="release_candidate"):
    root = Path(root)
    (root / "scripts").mkdir(parents=True)
    (root / "config").mkdir()
    (root / "modules" / "10_degradome").mkdir(parents=True)
    (root / "scripts" / "project.sh").write_text("#!/bin/bash\n")
    (root / "modules" / "10_degradome" / "run.slurm").write_text("#!/usr/bin/env bash\n")
    (root / "config" / "mainline.json").write_text(
        json.dumps({"version": version, "status": status, "tree": str(root.resolve())}) + "\n"
    )
    return root


class ModuleIdentityTests(unittest.TestCase):
    def test_accepts_declared_rc_and_official_directory_names(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            rc = _tree(tmp / "v2.3.0-rc1", "v2.3.0-rc1")
            identity = validate_module_entry("10_degradome", rc / "modules" / "10_degradome")
            self.assertEqual(identity["version"], "v2.3.0-rc1")
            official = _tree(tmp / "v2.3.0", "v2.3.0", status="published")
            identity = validate_module_entry("10_degradome", official / "modules" / "10_degradome")
            self.assertEqual(identity["version"], "v2.3.0")
            self.assertEqual(identity["status"], "published")

    def test_rejects_rename_without_updating_contract(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            # 只把目录改名为正式版，契约仍写 rc1
            tree = _tree(tmp / "v2.3.0", "v2.3.0-rc1")
            with self.assertRaises(ModuleIdentityError) as ctx:
                validate_module_entry("10_degradome", tree / "modules" / "10_degradome")
            self.assertIn("不一致", str(ctx.exception))

    def test_rejects_wrong_module_name(self):
        with tempfile.TemporaryDirectory() as tmp:
            tree = _tree(Path(tmp) / "v2.3.0-rc1", "v2.3.0-rc1")
            with self.assertRaises(ModuleIdentityError):
                validate_module_entry("09_target_prediction", tree / "modules" / "10_degradome")


class ArchiveAndResumeTests(unittest.TestCase):
    def test_archive_moves_without_deleting_and_blocks_nonempty_resume(self):
        sys.path.insert(0, str(ROOT / "scripts"))
        from archive_step_output import archive_step_output, ArchiveError
        from verify_completed_steps import verify_steps, CompletedStepError

        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            module = tmp / "modules" / "10_degradome"
            results = module / "05_link_results" / "results"
            results.mkdir(parents=True)
            (results / "all").mkdir()
            (results / "all" / "cleavage_sites.tsv").write_text("header\nrow\n")
            record = archive_step_output(
                module,
                "05_link_results",
                "作业失败后的部分输出",
                job_id="77725",
            )
            archived = Path(record["destination"])
            self.assertTrue((archived / "all" / "cleavage_sites.tsv").is_file())
            self.assertFalse(results.exists())
            self.assertTrue((module / "archive" / "attempt-77725" / "README.md").is_file())
            # 再次归档同一目标应失败
            results.mkdir()
            (results / "x.txt").write_text("x\n")
            with self.assertRaises(ArchiveError):
                archive_step_output(module, "05_link_results", "again", job_id="77725")
            # 已完成步骤核验
            four = module / "04_collect_results" / "results"
            four.mkdir(parents=True)
            done = four / "complete.done"
            done.write_text("official_results_restored_and_real_peaks_plotted\n")
            src = four / "a.tsv"
            src.write_text("a\n")
            import hashlib
            digest = hashlib.sha256(src.read_bytes()).hexdigest()
            (four / "sources.json").write_text(json.dumps({"source_sha256": {str(src): digest}}) + "\n")
            reports = verify_steps(module, ["04_collect_results"])
            self.assertEqual(reports[0]["complete_text"], "official_results_restored_and_real_peaks_plotted")
            done.write_text("changed\n")
            with self.assertRaises((CompletedStepError, Exception)):
                verify_steps(
                    module,
                    ["04_collect_results"],
                    lock={"steps": {"04_collect_results": {"complete_text": "official_results_restored_and_real_peaks_plotted"}}},
                )


if __name__ == "__main__":
    unittest.main()
