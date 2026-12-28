"""模拟 Java 调用和零命中，确保缺少指定引擎时不回退或冒充成功。"""
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import sys
import subprocess
import unittest
from unittest.mock import patch

import run_java


class Engine(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.work = self.root/"job"
        self.work.mkdir()
        for name in ("mature.fa", "transcripts.fa"):
            (self.work/name).write_text(">entry\nACGC\n")
        (self.root/"scripts").mkdir()
        (self.root/"scripts/sRNAminer.jar").touch()
        self.tool = self.root/"fasta36/bin/fasta36"
        self.tool.parent.mkdir(parents=True)
        self.tool.touch(mode=0o755)
        shim = self.root/"shims/fasta36"
        shim.parent.mkdir()
        shim.touch(mode=0o755)
        package = SimpleNamespace(sRNAminer=SimpleNamespace(__file__=str(self.root/"entry.py")))
        self.modules = {"sRNAminer": package, "sRNAminer.sRNAminer": package.sRNAminer}

    def execute(self, called=True, output=""):
        def simulate(command, cwd, env, stdout, **args):
            self.assertEqual(command[command.index("--maxThreadNum")+1], "16")
            self.assertEqual(env["SRNAMINER_ALIGNER"], str(self.tool))
            self.assertTrue(args["check"])
            if called:
                (cwd/"aligner.stderr.log").touch()
            (cwd/"targets.partial").write_text(output)
            stdout.write("Totally [1] to be Executed\nSubJob [1] is Finished\nEnd: ..... Finished ......\n")
        with patch.dict(sys.modules, self.modules), patch.object(run_java, "__file__", str(self.root/"run_java.py")), \
             patch("shutil.which", return_value="java"), patch("subprocess.run", side_effect=simulate):
            run_java.run(self.work)

    def shim(self, *args, exit_code=0):
        script = Path(__file__).resolve().parent/"shims/fasta36"
        self.tool.write_text('#!/usr/bin/env bash\nprintf "%s\\n" "$@"\nexit ' + str(exit_code) + '\n')
        env = dict(SRNAMINER_ALIGNER=str(self.tool), SRNAMINER_LOG_DIR=str(self.work),
                   SRNAMINER_FAILURE=str(self.work/"aligner.failed"))
        return subprocess.run([str(script), *args], env=env, capture_output=True, text=True)

    def test_only_worker_count_changes(self):
        p = self.shim("-E", "10000.0", "-T", "16", "-i", "-U", "query 1.fa", "ref.fa")
        self.assertEqual(p.returncode, 0)
        self.assertEqual(p.stdout.splitlines(), ["-E", "10000.0", "-T", "1", "-i", "-U", "query 1.fa", "ref.fa"])
        self.assertFalse((self.work/"aligner.failed").exists())

    def test_invalid_thread_option(self):
        for args in [[], ["-T"], ["-T", "8"], ["-T", "16", "-T", "16"]]:
            with self.subTest(args=args):
                answer = self.shim(*args)
                self.assertEqual(answer.returncode, 2)
                self.assertEqual(answer.stdout, "")
        self.assertEqual(len((self.work/"aligner.failed").read_text().splitlines()), 4)

    def test_propagates_failure(self):
        self.assertEqual(self.shim("-T", "16", exit_code=17).returncode, 17)
        self.assertIn("17", (self.work/"aligner.failed").read_text())

    def test_empty(self):
        self.execute()

    def test_missing_engine(self):
        self.tool.chmod(0o644)
        with self.assertRaisesRegex(SystemExit, "build_fasta36"):
            self.execute()

    def test_not_called(self):
        with self.assertRaisesRegex(SystemExit, "未全部"):
            self.execute(called=False)

    def test_invalid_record(self):
        with self.assertRaisesRegex(SystemExit, "格式"):
            self.execute(output="missing\tentry\n")
