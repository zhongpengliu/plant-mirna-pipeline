"""仅在临时合成数据上测试可选入口。两种 FastQC 配置的其他模块须相同。"""
import gzip
import random
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from zipfile import ZipFile

import batch
import findadapt as fa
from project import MIRNA_PANEL

ADAPTER = "CGACGATTCTCACAGTAGTGCGCATGTACGGCCGTTCAGTTC"


class DiagnosticTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.source = self.folder/"toy"/"A.fq.gz"
        self.source.parent.mkdir()
        refs = MIRNA_PANEL.read_text().splitlines()[1::2]
        rng = random.Random(122)
        with gzip.open(self.source, "wt") as out:
            for i in range(8000):
                insert = rng.choice(refs) if i%3 == 0 else "".join(rng.choices("ACGT", k=22))
                seq = (insert + ADAPTER)[:51]
                q = ("#" if i%500 == 0 else "I") + "I"*50
                out.write(f"@INS:1:F:2:{1101+i%3}:4:{i} 1:N:0:AT\n{seq}\n+\n{q}\n")

    def test_tile_switch(self):
        reports = []
        for enabled in (False, True):
            out = self.folder/str(enabled)
            (out/"fastqc").mkdir(parents=True)
            with patch.object(batch, "PER_TILE", enabled):
                batch.qc_tools(self.source, out)
            with ZipFile(out/"fastqc/A_fastqc.zip") as archive:
                text = archive.read("A_fastqc/summary.txt").decode()
            self.assertEqual("Per tile sequence quality" in text, enabled)
            reports.append([s for s in text.splitlines() if "Per tile sequence quality" not in s])
        self.assertEqual(reports[0], reports[1])

    def test_error_with_zero_exit_code(self):
        row = {"3p_seq":ADAPTER[:12], "total_reads":"60", "5p_phase":"0", "3p_phase":"1",
               "3p_ratio":"1.0", "5p_ratio":"1.0"}
        bad = fa.result(row, "ERROR recusive run round = 7", 0)
        self.assertEqual((bad["log_flag"],bad["phase3"]), ("RECURSION_LIMIT","1"))
        self.assertEqual(fa.result(row,"DEBUG recursive run round 2",0)["log_flag"], "OK")
        self.assertEqual(fa.result(row, "INFO ready", 1)["log_flag"], "ERROR")
        self.assertEqual(fa.result({}, "INFO", 0)["log_flag"], "NO_RESULT")

    def test_findadapt(self):
        before = self.source.read_bytes()
        result = fa.predict(self.source.parent, 8000)
        with self.assertRaises(FileExistsError):
            fa.predict(self.source.parent, 8000)
        self.assertEqual(result["FindAdapt"][:12], ADAPTER[:12])
        self.assertEqual((result["phase5"], result["phase3"]), ("0", "0"))
        self.assertEqual(self.source.read_bytes(), before)
        self.assertEqual(result["log_flag"], "OK")
