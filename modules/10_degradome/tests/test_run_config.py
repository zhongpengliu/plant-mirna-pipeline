#!/usr/bin/env python3
"""资源契约单元与集成测试。使用夹具，不运行 PAREsnip2，不扫描巨大文件。"""
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
SCRIPTS = ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS))

import run_config  # noqa: E402
from run_config import (  # noqa: E402
    ResourceContractError,
    apply_run_overlay,
    effective_compute_resources,
    java_tool_options,
    paresnip2_heap_gb,
    parse_sbatch_resources,
    read_run_overlay,
)


class HeapTests(unittest.TestCase):
    def test_128_gives_96_and_overhead(self):
        self.assertEqual(paresnip2_heap_gb(128), 96)
        self.assertEqual(java_tool_options(96), "-Xmx96g -Djava.awt.headless=true")

    def test_440_gives_330(self):
        self.assertEqual(paresnip2_heap_gb(440), 330)

    def test_rejects_too_small_memory(self):
        with self.assertRaises(ResourceContractError):
            paresnip2_heap_gb(3)

    def test_rejects_heap_without_overhead(self):
        # 公式在正常正整数下总有 1/4 余量；非法直接调用已被最小内存拦住。
        with self.assertRaises(ResourceContractError):
            paresnip2_heap_gb(0)


class OverlayTests(unittest.TestCase):
    def test_no_overlay(self):
        self.assertIsNone(read_run_overlay({}))

    def test_env_overlay(self):
        overlay = read_run_overlay({"MIRNA_RUN_THREADS": "16", "MIRNA_RUN_MEMORY_GB": "128"})
        self.assertEqual(overlay.threads, 16)
        self.assertEqual(overlay.memory_gb, 128)

    def test_file_then_env_wins(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "run.env"
            path.write_text("THREADS=8\nMEMORY_GB=32\n")
            overlay = read_run_overlay({
                "MIRNA_RUN_CONTRACT": str(path),
                "MIRNA_RUN_THREADS": "16",
                "MIRNA_RUN_MEMORY_GB": "128",
            })
            self.assertEqual((overlay.threads, overlay.memory_gb), (16, 128))

    def test_unknown_file_key_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "run.env"
            path.write_text("THREADS=16\nMEMORY_GB=128\nFOO=1\n")
            with self.assertRaises(ResourceContractError):
                read_run_overlay({"MIRNA_RUN_CONTRACT": str(path)})

    def test_apply_overlay_changes_config(self):
        config = {"MIRNA_THREADS": "64", "MIRNA_MEMORY_GB": "440"}
        updated = apply_run_overlay(
            config, {"MIRNA_RUN_THREADS": "16", "MIRNA_RUN_MEMORY_GB": "128"}
        )
        self.assertEqual(updated["MIRNA_THREADS"], "16")
        self.assertEqual(updated["MIRNA_MEMORY_GB"], "128")
        self.assertEqual(config["MIRNA_THREADS"], "64")

    def test_incomplete_overlay_fails(self):
        with self.assertRaises(ResourceContractError):
            read_run_overlay({"MIRNA_RUN_THREADS": "16"})

    def test_illegal_values_fail(self):
        with self.assertRaises(ResourceContractError):
            read_run_overlay({"MIRNA_RUN_THREADS": "0", "MIRNA_RUN_MEMORY_GB": "128"})
        with self.assertRaises(ResourceContractError):
            read_run_overlay({"MIRNA_RUN_THREADS": "16", "MIRNA_RUN_MEMORY_GB": "-1"})


class EffectiveResourceTests(unittest.TestCase):
    def test_login_without_overlay_is_rejected(self):
        config = {"MIRNA_THREADS": "64", "MIRNA_MEMORY_GB": "440"}
        with self.assertRaises(ResourceContractError) as ctx:
            effective_compute_resources(config, environ={}, require_allocation=True)
        self.assertIn("无作业分配", str(ctx.exception))

    def test_overlay_without_slurm_is_allowed_for_tests(self):
        environ = {"MIRNA_RUN_THREADS": "16", "MIRNA_RUN_MEMORY_GB": "128"}
        config = apply_run_overlay({"MIRNA_THREADS": "64", "MIRNA_MEMORY_GB": "440"}, environ)
        resources = effective_compute_resources(config, environ=environ)
        self.assertEqual((resources.threads, resources.memory_gb, resources.heap_gb), (16, 128, 96))
        self.assertEqual(resources.java_tool_options, "-Xmx96g -Djava.awt.headless=true")

    def test_mismatch_between_settings_and_overlay_fails(self):
        config = {"MIRNA_THREADS": "64", "MIRNA_MEMORY_GB": "440"}
        environ = {"MIRNA_RUN_THREADS": "16", "MIRNA_RUN_MEMORY_GB": "128"}
        with self.assertRaises(ResourceContractError):
            effective_compute_resources(config, environ=environ)

    def test_slurm_16_128_matches(self):
        environ = {
            "MIRNA_RUN_THREADS": "16",
            "MIRNA_RUN_MEMORY_GB": "128",
            "SLURM_JOB_ID": "77799",
            "SLURM_CPUS_PER_TASK": "16",
            "SLURM_MEM_PER_NODE": "128G",
        }
        config = apply_run_overlay({"MIRNA_THREADS": "64", "MIRNA_MEMORY_GB": "440"}, environ)
        resources = effective_compute_resources(config, environ=environ)
        self.assertEqual(resources.source, "run_overlay+slurm")
        self.assertEqual(resources.heap_gb, 96)

    def test_project_default_64_440_on_16_128_allocation_fails(self):
        environ = {
            "SLURM_JOB_ID": "77714",
            "SLURM_CPUS_PER_TASK": "16",
            "SLURM_MEM_PER_NODE": "128G",
        }
        config = {"MIRNA_THREADS": "64", "MIRNA_MEMORY_GB": "440"}
        with self.assertRaises(ResourceContractError) as ctx:
            effective_compute_resources(config, environ=environ)
        self.assertIn("超过", str(ctx.exception))

    def test_mem_mib_131072_is_128g(self):
        environ = {
            "MIRNA_RUN_THREADS": "16",
            "MIRNA_RUN_MEMORY_GB": "128",
            "SLURM_JOB_ID": "1",
            "SLURM_CPUS_PER_TASK": "16",
            "SLURM_MEM_PER_NODE": "131072",
        }
        config = apply_run_overlay({"MIRNA_THREADS": "64", "MIRNA_MEMORY_GB": "440"}, environ)
        resources = effective_compute_resources(config, environ=environ)
        self.assertEqual(resources.slurm_memory_gb, 128)


class SettingsIntegrationTests(unittest.TestCase):
    """对着真实 project.env（64/440）复现冲突并验证修复。只读配置，无重计算。"""

    def test_settings_without_overlay_still_reads_project_env(self):
        env = {k: v for k, v in os.environ.items() if not k.startswith("MIRNA_")}
        env["PYTHONPATH"] = str(SCRIPTS)
        proc = subprocess.run(
            [sys.executable, "-c",
             "from project import settings; s=settings(%r); "
             "print(s['MIRNA_THREADS']+' '+s['MIRNA_MEMORY_GB'])" % str(ROOT)],
            cwd=str(ROOT), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            universal_newlines=True,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(proc.stdout.strip(), "64 440")

    def test_plain_MIRNA_THREADS_is_not_an_overlay(self):
        # 旧包装只 export MIRNA_THREADS，settings() 仍应读到 project.env（77714 根因复现）。
        env = {k: v for k, v in os.environ.items() if not k.startswith("MIRNA_")}
        env["PYTHONPATH"] = str(SCRIPTS)
        env["MIRNA_THREADS"] = "16"
        env["MIRNA_MEMORY_GB"] = "128"
        proc = subprocess.run(
            [sys.executable, "-c",
             "from project import settings; s=settings(%r); "
             "print(s['MIRNA_THREADS']+' '+s['MIRNA_MEMORY_GB'])" % str(ROOT)],
            cwd=str(ROOT), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            universal_newlines=True,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(proc.stdout.strip(), "64 440")

    def test_settings_honors_run_overlay(self):
        env = {k: v for k, v in os.environ.items() if not k.startswith("MIRNA_")}
        env["PYTHONPATH"] = str(SCRIPTS)
        env["MIRNA_RUN_THREADS"] = "16"
        env["MIRNA_RUN_MEMORY_GB"] = "128"
        proc = subprocess.run(
            [sys.executable, "-c",
             "from project import settings; s=settings(%r); "
             "print(s['MIRNA_THREADS']+' '+s['MIRNA_MEMORY_GB'])" % str(ROOT)],
            cwd=str(ROOT), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            universal_newlines=True,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(proc.stdout.strip(), "16 128")

    def test_subprocess_settings_matches_parent_overlay(self):
        env = {k: v for k, v in os.environ.items() if not k.startswith("MIRNA_")}
        env["PYTHONPATH"] = str(SCRIPTS)
        env["MIRNA_RUN_THREADS"] = "16"
        env["MIRNA_RUN_MEMORY_GB"] = "128"
        code = (
            "import sys; sys.path.insert(0, %r); from project import settings; "
            "s=settings(%r); print(s['MIRNA_THREADS']+' '+s['MIRNA_MEMORY_GB'])"
        ) % (str(SCRIPTS), str(ROOT))
        parent = subprocess.run(
            [sys.executable, "-c", code], cwd=str(ROOT), env=env,
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True,
        )
        self.assertEqual(parent.returncode, 0, parent.stderr)
        child = subprocess.run(
            [sys.executable, "-c", code], cwd=str(ROOT), env=env,
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True,
        )
        self.assertEqual(child.returncode, 0, child.stderr)
        self.assertEqual(parent.stdout.strip(), "16 128")
        self.assertEqual(child.stdout.strip(), "16 128")

class SbatchParseTests(unittest.TestCase):
    def test_parse_script(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "run.slurm"
            path.write_text("#SBATCH --cpus-per-task=16\n#SBATCH --mem=128G\n")
            self.assertEqual(parse_sbatch_resources(path), (16, 128))


if __name__ == "__main__":
    unittest.main()
