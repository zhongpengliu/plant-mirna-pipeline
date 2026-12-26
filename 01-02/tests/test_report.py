"""合计按读数加权。仅用微型内存数据，不依赖项目已完成的结果。"""
import importlib
import unittest
from unittest.mock import patch

report = importlib.import_module("02_report")


def records():
    rows = {}
    for sample, n, retained in [("A", 5, 1), ("B", 20, 18)]:
        def add(path, **fields):
            rows.setdefault(path, []).append(dict(sample=sample, **fields))
        add("release.tsv", status="PASS")
        add("01b_validation/adapters.tsv", decision="fixed_only")
        add("01a_raw_qc/raw_qc_summary.tsv", review="PASS")
        add("02a_clean/cleaning.tsv", group="G", adapter_3p="TGGAATTCTCGG", mode='fixed_adapter',
            structure_01b="PASS", decision="fixed_only")
        add("02b_clean_qc/qc_summary.tsv", reads=retained, checks="PASS", min_len=22, max_len=22, N_bases=0)
        add("02c_retention/summary.tsv", raw=n, untrimmed=0, too_short=0, zero_nt=0, short_nonzero=0,
            too_long=0, eligible=n, fail_N=0, fail_AER=n-retained, clean=retained, checks="PASS")
        add("02c_retention/length_retention.tsv", length="22", insert_reads=n, eligible=n, clean=retained,
            fail_N=0, fail_AER=n-retained)
        for stage in ("raw","eligible","clean"):
            size = retained if stage == "clean" else n
            add("02c_retention/stage_summary.tsv", stage=stage, reads=size, bases=size*22, Q_ge30=22*size, probe_hits=0)
            add("02c_retention/cycle_quality.tsv", stage=stage, source="all", length="all", cycle="22",
                reads=size, Q_lt20=0, N=0, Q_ge30=size)
    return rows


class ReportTest(unittest.TestCase):
    def test_partial_or_all_failed(self):
        data = records()
        with patch.object(report, "table", side_effect=lambda p:data[str(p)]):
            data["release.tsv"][0]["status"] = "FAIL"
            result = report.summarize()
            self.assertEqual(result["summary"][0]["raw"],20)
            self.assertEqual([s["sample"] for s in result["samples"]],["B"])
            self.assertEqual(len(result["releases"]),2)
            data["release.tsv"][1]["status"] = "FAIL"
            empty = report.summarize()
            self.assertEqual(empty["summary"],[])
            self.assertEqual(empty["samples"],[])
            self.assertEqual(len(empty["releases"]),2)

    def test_weighting_and_incomplete_counts(self):
        data = records()
        with patch.object(report, "table", side_effect=lambda p:data[str(p)]):
            result = report.summarize()
            self.assertEqual(result["summary"][0]["yield_pct"], 76)
            self.assertEqual(result["summary"][0]["raw"], 25)
            self.assertIsNone(result["focus"])
            data["02c_retention/summary.tsv"][0]["fail_AER"] = 0
            with self.assertRaises(ValueError):
                report.summarize()
