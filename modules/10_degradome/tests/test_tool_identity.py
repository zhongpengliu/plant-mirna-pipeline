#!/usr/bin/env python3
"""工具/输入身份测试。只用临时夹具，不改真实安装或已验收输入。"""
import json
import sys
import tempfile
import unittest
from pathlib import Path

MODULE_LIB = Path(__file__).resolve().parents[1] / "lib"
sys.path.insert(0, str(MODULE_LIB))

from tool_identity import (  # noqa: E402
    IdentityError,
    capture_execution_identity,
    compare_execution_identity,
    finalize_if_stable,
    sha256,
)


def _write(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


class IdentityTests(unittest.TestCase):
    def _fixture(self, tmp):
        tmp = Path(tmp)
        jar = _write(tmp / "ServerWorkbench.jar", "jar-bytes")
        rules = _write(tmp / "allen.cfg", "rules")
        rnaplex = _write(tmp / "RNAplex", "plex")
        patman = _write(tmp / "patman", "pat")
        probe = _write(tmp / "probe.json", "{}")
        first_wrapper = _write(tmp / "mamba" / "bin" / "paresnip2", "#!/mamba/python\nfirst\n")
        pixi_wrapper = _write(tmp / "pixi" / "bin" / "paresnip2", "#!/pixi/python\ncurrent\n")
        mature = _write(tmp / "mature.fa", ">a\nACGT\n")
        install_json = _write(tmp / "paresnip2.install.json", "{}")
        install = {
            "version": "UEA_Workbench_4.7_update",
            "jar_path": str(jar),
            "jar_sha256": sha256(jar),
            "rules_path": str(rules),
            "rules_sha256": sha256(rules),
            "rnaplex_path": str(rnaplex),
            "rnaplex_sha256": sha256(rnaplex),
            "patman_path": str(patman),
            "patman_sha256": sha256(patman),
            "probe_report_path": str(probe),
            "probe_report_sha256": sha256(probe),
            "wrapper_path": str(first_wrapper),
            "wrapper_sha256": sha256(first_wrapper),
        }
        install_json.write_text(json.dumps(install))
        return {
            "install": install,
            "install_json": install_json,
            "pixi_wrapper": pixi_wrapper,
            "first_wrapper": first_wrapper,
            "jar": jar,
            "rules": rules,
            "mature": mature,
        }

    def test_pixi_wrapper_differs_from_first_install_but_snapshot_is_stable(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = self._fixture(tmp)
            self.assertNotEqual(sha256(fx["pixi_wrapper"]), fx["install"]["wrapper_sha256"])
            snap = capture_execution_identity(
                fx["install"], fx["pixi_wrapper"], {"mature": fx["mature"]}, fx["install_json"]
            )
            self.assertFalse(snap["entry"]["matches_first_install_wrapper"])
            self.assertEqual(snap["entry"]["wrapper"]["sha256"], sha256(fx["pixi_wrapper"]))
            self.assertEqual(snap["core"]["jar"]["sha256"], fx["install"]["jar_sha256"])
            after = compare_execution_identity(snap)
            self.assertEqual(after["entry"]["wrapper"]["sha256"], snap["entry"]["wrapper"]["sha256"])

    def test_changed_input_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = self._fixture(tmp)
            snap = capture_execution_identity(
                fx["install"], fx["pixi_wrapper"], {"mature": fx["mature"]}, fx["install_json"]
            )
            fx["mature"].write_text(">a\nTTTT\n")
            with self.assertRaises(IdentityError) as ctx:
                compare_execution_identity(snap)
            self.assertIn("输入 mature", str(ctx.exception))

    def test_changed_jar_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = self._fixture(tmp)
            snap = capture_execution_identity(
                fx["install"], fx["pixi_wrapper"], {"mature": fx["mature"]}, fx["install_json"]
            )
            fx["jar"].write_text("tampered-jar")
            with self.assertRaises(IdentityError) as ctx:
                compare_execution_identity(snap)
            self.assertIn("核心 jar", str(ctx.exception))

    def test_changed_rules_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = self._fixture(tmp)
            snap = capture_execution_identity(
                fx["install"], fx["pixi_wrapper"], {"mature": fx["mature"]}, fx["install_json"]
            )
            fx["rules"].write_text("tampered-rules")
            with self.assertRaises(IdentityError) as ctx:
                compare_execution_identity(snap)
            self.assertIn("核心 rules", str(ctx.exception))

    def test_changed_current_wrapper_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = self._fixture(tmp)
            snap = capture_execution_identity(
                fx["install"], fx["pixi_wrapper"], {"mature": fx["mature"]}, fx["install_json"]
            )
            fx["pixi_wrapper"].write_text("#!/pixi/python\nchanged\n")
            with self.assertRaises(IdentityError):
                compare_execution_identity(snap)

    def test_install_record_mismatch_at_capture_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = self._fixture(tmp)
            fx["install"]["jar_sha256"] = "0" * 64
            with self.assertRaises(IdentityError) as ctx:
                capture_execution_identity(
                    fx["install"], fx["pixi_wrapper"], {"mature": fx["mature"]}, fx["install_json"]
                )
            self.assertIn("核心jar", str(ctx.exception).replace(" ", ""))

    def test_partial_results_not_marked_complete_when_identity_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = self._fixture(tmp)
            out = Path(tmp) / "results"
            out.mkdir()
            (out / "Op_H1").mkdir()
            (out / "Op_H1" / "results.csv").write_text("partial\n")
            snap = capture_execution_identity(
                fx["install"], fx["pixi_wrapper"], {"mature": fx["mature"]}, fx["install_json"]
            )
            fx["mature"].write_text(">changed\nA\n")

            def write_payload(_after):
                (out / "sources.json").write_text("{}")

            def write_complete():
                (out / "complete.done").write_text("should-not-write\n")

            with self.assertRaises(IdentityError):
                finalize_if_stable(out, snap, write_complete, write_payload)
            self.assertFalse((out / "complete.done").exists())
            self.assertFalse((out / "sources.json").exists())
            self.assertTrue((out / "Op_H1" / "results.csv").exists())

    def test_stable_snapshot_writes_complete(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = self._fixture(tmp)
            out = Path(tmp) / "results"
            out.mkdir()
            snap = capture_execution_identity(
                fx["install"], fx["pixi_wrapper"], {"mature": fx["mature"]}, fx["install_json"]
            )

            def write_payload(_after):
                (out / "sources.json").write_text('{"ok":true}\n')

            def write_complete():
                (out / "complete.done").write_text("done\n")

            finalize_if_stable(out, snap, write_complete, write_payload)
            self.assertTrue((out / "complete.done").is_file())


if __name__ == "__main__":
    unittest.main()
