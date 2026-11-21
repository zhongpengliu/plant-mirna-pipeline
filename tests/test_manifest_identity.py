#!/usr/bin/env python3
"""跨工程根清单解析回归：相对路径不得拼到当前消费树。"""
from __future__ import annotations

import hashlib
import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from manifest_identity import (  # noqa: E402
    ManifestIdentityError,
    project_root_for,
    resolve_recorded_path,
    sha256_file,
    verify_source_manifest,
)


def _write(path, text="data\n"):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def _project(root):
    root = Path(root)
    (root / "scripts").mkdir(parents=True)
    (root / "modules").mkdir(parents=True)
    (root / "scripts" / "project.sh").write_text("#!/bin/bash\n")
    (root / "config").mkdir(exist_ok=True)
    return root


def _digest(path):
    return sha256_file(path)


class ManifestIdentityTests(unittest.TestCase):
    def test_relative_paths_resolve_against_manifest_owner_not_consumer(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            upstream = _project(tmp / "v2.2.0")
            consumer = _project(tmp / "v2.3.0-rc1")
            mature = _write(
                upstream / "modules/_09_tier12_20261119/01_prepare_inputs/results/sequences/mature.fa",
                ">a\nACGT\n",
            )
            results = upstream / "modules/_09_tier12_20261119/04_filter_differential/results"
            _write(results / "complete.done", "ok\n")
            relative = "modules/_09_tier12_20261119/01_prepare_inputs/results/sequences/mature.fa"
            manifest = results / "sources.json"
            manifest.write_text(json.dumps({"source_sha256": {relative: _digest(mature)}}) + "\n")

            self.assertEqual(project_root_for(manifest), upstream.resolve())
            resolved = resolve_recorded_path(relative, manifest)
            self.assertEqual(resolved.resolve(), mature.resolve())
            self.assertFalse((consumer / relative).exists())

            sources = {}
            verify_source_manifest(results, sources, configured_roots=(consumer, upstream))
            self.assertEqual(sources[str(resolved)], _digest(mature))
            # 错误做法：把相对路径拼到当前 RC 根，应找不到文件
            wrong = consumer / relative
            self.assertFalse(wrong.exists())

    def test_consumer_root_must_not_be_used_when_file_only_exists_there_with_wrong_owner(self):
        """清单属于上游树时，即使消费树放了同名相对路径，也不得改用消费树文件。"""
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            upstream = _project(tmp / "v2.2.0")
            consumer = _project(tmp / "v2.3.0-rc1")
            real = _write(
                upstream / "modules/_09_tier12_20261119/01_prepare_inputs/results/sequences/mature.fa",
                ">real\nACGT\n",
            )
            decoy = _write(
                consumer / "modules/_09_tier12_20261119/01_prepare_inputs/results/sequences/mature.fa",
                ">decoy\nTTTT\n",
            )
            results = upstream / "modules/_09_tier12_20261119/04_filter_differential/results"
            _write(results / "complete.done", "ok\n")
            relative = "modules/_09_tier12_20261119/01_prepare_inputs/results/sequences/mature.fa"
            (results / "sources.json").write_text(json.dumps({"source_sha256": {relative: _digest(real)}}) + "\n")
            sources = {}
            verify_source_manifest(results, sources, configured_roots=(consumer,))
            self.assertEqual(sources[str(real.resolve())] if str(real.resolve()) in sources else sources[str(real)], _digest(real))
            self.assertNotIn(_digest(decoy), set(sources.values()) - {_digest(results / "sources.json")})

    def test_hash_mismatch_still_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            upstream = _project(tmp / "v2.2.0")
            mature = _write(upstream / "modules/x/results/mature.fa", ">a\nACGT\n")
            results = upstream / "modules/x/results"
            _write(results / "complete.done", "ok\n")
            (results / "sources.json").write_text(
                json.dumps({"source_sha256": {"modules/x/results/mature.fa": "0" * 64}}) + "\n"
            )
            with self.assertRaises(ManifestIdentityError) as ctx:
                verify_source_manifest(results, {})
            self.assertIn("已变化", str(ctx.exception))
            self.assertTrue(mature.is_file())

    def test_absolute_paths_are_used_as_recorded(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            current = _project(tmp / "v2.3.0-rc1")
            collected = current / "modules/10_degradome/04_collect_results/results"
            done = _write(collected / "complete.done", "official_results_restored_and_real_peaks_plotted\n")
            manifest = collected / "sources.json"
            digest = _digest(done)
            manifest.write_text(json.dumps({"source_sha256": {str(done.resolve()): digest}}) + "\n")
            sources = {}
            verify_source_manifest(collected, sources, configured_roots=(current,))
            self.assertEqual(sources[str(done.resolve())], digest)

    def test_missing_complete_or_file_fails_without_bypass(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            upstream = _project(tmp / "v2.2.0")
            results = upstream / "modules/x/results"
            results.mkdir(parents=True)
            (results / "sources.json").write_text(json.dumps({"source_sha256": {"modules/x/results/missing.fa": "abc"}}) + "\n")
            with self.assertRaises(ManifestIdentityError):
                verify_source_manifest(results, {})
            _write(results / "complete.done", "ok\n")
            with self.assertRaises(ManifestIdentityError) as ctx:
                verify_source_manifest(results, {})
            self.assertIn("无法解析", str(ctx.exception))

    def test_configured_upstream_root_can_locate_relative_path(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            # 清单被复制到无工程标记的目录时，仍可通过已配置上游树解析
            upstream = _project(tmp / "v2.2.0")
            mature = _write(upstream / "modules/ref/mature.fa", ">a\nACGT\n")
            orphan = tmp / "orphan" / "results"
            _write(orphan / "complete.done", "ok\n")
            relative = "modules/ref/mature.fa"
            (orphan / "sources.json").write_text(json.dumps({"source_sha256": {relative: _digest(mature)}}) + "\n")
            sources = {}
            verify_source_manifest(orphan, sources, configured_roots=(upstream,))
            self.assertEqual(sources[str((upstream / relative).resolve())], _digest(mature))


if __name__ == "__main__":
    unittest.main()
