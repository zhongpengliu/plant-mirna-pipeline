"""小型计算核验，不接触实际 FASTQ。根目录运行 python -B -m unittest discover -s tests -t . -v。"""
import csv
import gzip
import importlib
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from fastq_io import read_samples, records
from quality_by_tile import UNKNOWN, cycle_metrics, scan, source_key, union_counts
from tile_diagnosis import diagnose, other_medians, ranges

a = importlib.import_module("01a_raw_qc")
b = importlib.import_module("optional_tiles")


def record(run, lane, tile, seq, q):
    return f"@INS:{run}:ABC:{lane}:{tile}:25:61 1:N:0:AA\n{seq}\n+\n{q}\n".encode()


class TestRawQC(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.path = self.root / "A.fq.gz"

    def save(self, data):
        self.path.write_bytes(gzip.compress(data))

    def test_invalid_and_truncated(self):
        self.save(record(1, 1, 1, "ACT", "II"))
        with self.assertRaises(ValueError):
            list(records(self.path))
        self.save(record(1, 1, 1, "AG", "I "))
        with self.assertRaises(ValueError):
            a.check_fastq(self.path)
        self.save(record(1, 1, 1, "AC", "II"))
        self.path.write_bytes(self.path.read_bytes()[:-6])
        with self.assertRaises((EOFError, OSError, ValueError)):
            list(records(self.path))

    def test_manifest(self):
        self.save(record(1, 1, 1, "AC", "II"))
        table = self.root/"samples.tsv"
        table.write_text("sample\tgroup\treplicate\tfastq\n" + "A\tT\t1\tA.fq.gz\n"*2)
        with self.assertRaises(ValueError):
            read_samples(table, self.root)

    def test_quality_boundaries_and_union(self):
        # ASCII 43/53/63 = Q10/Q20/Q30。N 可同时伴随低 Q 或高 Q。
        self.save(record(2, 3, 4, "NANT", "+5?+") + record(2, 3, 4, "ACGT", "IIII")
                  + record(2, 3, 4, "NT", "II"))
        qc = a.check_fastq(self.path)
        self.assertEqual((qc["reads"], qc["N_reads"], qc["N_bases"]), (3, 2, 3))
        self.assertEqual((qc["Q20_bases"], qc["Q30_bases"]), (8, 7))
        self.assertEqual((sum(qc["phred"]), qc["phred"][10], qc["phred"][40]), (10, 2, 6))
        hist, masks, n_reads = scan(self.path)
        key = ("INS", "2", "ABC", "3", "4")
        stats = cycle_metrics(hist[key])
        self.assertEqual(n_reads, 2)
        self.assertEqual(stats["covered_reads"].tolist(), [3, 3, 2, 2])
        self.assertEqual(stats["low_or_N"].tolist(), [2, 0, 1, 1])
        self.assertEqual(union_counts(masks[key], [0, 2, 3]), (3, 2))
        self.assertEqual(union_counts(masks[key], [2, 3]), (2, 1))
        self.assertEqual(union_counts(masks[key], []), (0, 0))
        self.assertEqual(stats["Q_p50"].tolist(), [40, 40, 30, 10])
        self.assertAlmostEqual(stats["mean_error_prob"][0], (0.1+0.0002)/3)

    def test_same_tile_different_origins(self):
        keys = [source_key(record(run, lane, 1106, "A", "I"))
                for run, lane in [(1, 1), (2, 1), (1, 2)]]
        self.assertEqual(len(set(keys)), 3)
        self.assertEqual(source_key(b"@unstructured\n"), UNKNOWN)
        self.assertEqual(source_key(b"@x:3:A:2:2101:0:1:TTTT 1:N:0:T\n")[-1], "2101")

    def test_peers_and_small_strata(self):
        for n in range(6, 12):
            values = np.arange(n, dtype=float) % 4
            expected = [np.median(np.delete(values, i)) for i in range(n)]
            np.testing.assert_allclose(other_medians(values), expected)
        n = np.full((7, 3), 500)
        n[0, :] = 499
        q, low = np.full_like(n, 40), np.zeros_like(n)
        q[1, :] = [35, 38, 40]
        low[1, 2] = 5
        d = diagnose(n, q, low)
        self.assertFalse(d["assessable"][0].any())
        self.assertEqual(d["strong"][1].tolist(), [True, False, False])
        self.assertTrue(d["watch"][1].all())
        self.assertFalse(diagnose(n[:5], q[:5], low[:5])["assessable"].any())
        self.assertFalse(diagnose(n, q, low, known=False)["assessable"].any())
        self.assertEqual(ranges(np.array([0, 1, 2, 7, 9, 10])), "1-3,8,10-11")

    def test_source_comparison_across_cycles(self):
        # 同号 Tile 位于不同来源，只有 Run 1 的 1106 在周期 16–17 异常。
        tiles = [1101, 1102, 1103, 1104, 1105, 1106]
        self.save(b"".join(record(run, 2, t, "A"*51,
                                 "I"*15+"##"+"I"*34 if (run, t) == (1, 1106) else "I"*51)*500
                           for run in [1, 2] for t in tiles))
        row = dict(sample="A", group="G", review="WARN", fastq=self.path.name, **a.check_fastq(self.path))
        (self.root/"tile_cycle_quality").mkdir()
        with patch.object(b, "OUT", self.root), patch.object(b, "RAW", self.root):
            tables, _ = b.analyze(row)
        summary = tables["sample_impact"][0]
        self.assertEqual((summary["reads"], summary["known_sources"]), (6000, 2))
        self.assertEqual((summary["watch_cells"], summary["strong_cells"]), (2, 2))
        self.assertEqual((summary["watch_exposed"], summary["watch_hits"], summary["watch_excess"]),
                         (500, 500, 500))
        with gzip.open(self.root/"tile_cycle_quality/A.tsv.gz", "rt") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual(len(rows), 12*51)
            focus = [r["grade"] for r in rows if r["tile"] == "1106" and r["cycle"] == "17"]
            self.assertEqual(focus, ["STRONG", "OK"])
