"""模拟异常传播与同批比较，均不访问真实数据。"""
import tempfile
import signal
import subprocess
import unittest
from pathlib import Path
from unittest.mock import patch

from batch import run_samples
from release import batch_notes, release_row


class ReleaseTest(unittest.TestCase):
    def test_tool_signal_is_not_sample_failure(self):
        def crash(row):
            raise subprocess.CalledProcessError(-signal.SIGABRT, ["fastqc"])
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            with self.assertRaises(subprocess.CalledProcessError) as error:
                list(run_samples(crash, [dict(sample="test")], folder, threads=True))
            self.assertEqual(error.exception.returncode, -signal.SIGABRT)
            self.assertFalse((folder/"failures.tsv").exists())

    def test_isolation(self):
        rows = [dict(sample=k) for k in "abc"]
        def run(row):
            if row["sample"] == "b":
                raise ValueError("bad input")
            return row["sample"]
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            self.assertEqual(list(run_samples(run, rows, folder, threads=True)), ["a","c"])
            self.assertIn("bad input",(folder/"failures.tsv").read_text())
            with self.assertRaises(ZeroDivisionError):
                list(run_samples(lambda r:1/0,rows,folder,threads=True))

    def test_controls(self):
        def row(p, adapter="A", batch="X", status="PASS"):
            return dict(sample=f"{adapter}{p}", batch=batch, mode="fixed_adapter", status=status,
                        adapter_3p=adapter, adapter_pct=p, reason="-")
        rows = [row(99),row(99),row(99),row(84),row(83),row(99,"T"),
                row(40,"T","Y"),row(3,status="FAIL")]
        self.assertEqual([r["sample"] for r in batch_notes(rows)], ["A83", "T99"])
        self.assertEqual([r["status"] for r in rows], ["PASS"]*7+["FAIL"])
        self.assertEqual(rows[5]["adapter_3p"], "T")

    def test_no_bypass(self):
        meta = dict(sample="a",group="g",replicate=1)
        call = dict(mode="fixed_adapter", decision="fixed_only", adapter_3p="ACGT", structure_01b="PASS",
                    adapter_evidence="predicted_catalog", reason="-", status="PASS")
        raw = dict(reads="20",review="PASS",per_tile="PASS")
        run = dict(call, raw=20,clean=10)
        qc = dict(checks="PASS", reads=10, per_tile="FAIL", per_base_q="PASS", adapter_content="PASS")
        audit = dict(checks="PASS",raw=20,clean=10)
        with patch.object(Path,"is_file",return_value=True):
            notes = []
            for tile in ("PASS", "FAIL", "NA"):
                r = release_row(meta, call, dict(raw,per_tile=tile), run, dict(qc,per_tile=tile), audit, None, notes)
                self.assertEqual((r["status"], r["reason"]), ("PASS", "-"))
            self.assertEqual(notes, [])
            miscalled = dict(qc,per_base_q="FAIL",fastqc_encoding="Illumina 1.5")
            r = release_row(meta,call,raw,run,miscalled,dict(audit,Q30_pct=100),None,notes)
            self.assertEqual(r["status"],"PASS")
            self.assertEqual(notes[-1]["note"], "FASTQC_ENCODING")
            q = dict(qc,adapter_content="WARN")
            self.assertEqual(release_row(meta,call,raw,run,q,audit,None,notes)["status"],"PASS")
            self.assertEqual(notes[-1]["note"], "CLEAN_ADAPTER_CONTENT")
            for c, q, a in [(dict(call,status="FAIL"), qc, audit), (call, qc, {}),
                            (call, dict(qc,per_base_q="NA"), audit),
                            (call, dict(qc,adapter_content="NA"), audit),
                            (dict(call,status="WARN"), qc, audit),
                            (call, miscalled, dict(audit, Q30_pct=95)),
                            (call, dict(qc,reads=9), audit), (call, dict(qc,adapter_content="FAIL"), audit)]:
                r = release_row(meta, c, raw, run, q, a, None, notes)
                self.assertEqual((r["status"],r["clean_fastq"]), ("FAIL","-"))
