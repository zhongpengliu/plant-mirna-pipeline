"""合成读段核对分层抽样、双工具预测和故障分支。"""
import gzip
import importlib
import random
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import sampling
from fastq_io import records, write_table
from project import MIRNA_PANEL

a = importlib.import_module("01b_predict")
ADAPTER = "CGACGATTCTCACAGTAGTGCGCATGTACGGCCGTTCAGTTC"


class TestPredict(unittest.TestCase):
    def test_counts(self):
        counts = {"a": 1, "b": 14_000_002, "c": 9_001_005}
        split = sampling.allocate(counts)
        self.assertEqual([sum(s[p] for s in split.values()) for p in "ABC"],
                         [500000, 250000, 250000])
        for k, n in counts.items():
            self.assertLessEqual(sum(split[k].values()), n)
        self.assertEqual(sampling.allocate({"single": 19})["single"], dict(A=11, B=4, C=4))

    def test_offset(self):
        x, y = ADAPTER[:12], ADAPTER[1:13]
        pred = dict(DNApi=x, dnapi_flag="OK", FindAdapt=y, log_flag="OK", declared="AUTO")
        self.assertEqual(a.candidate_seeds(pred), {x:"DNApi", y:"FindAdapt"})
        self.assertEqual(a.candidate_seeds(dict(pred, FindAdapt=x)), {x:"DNApi|FindAdapt"})
        self.assertEqual(a.candidate_seeds(dict(pred, dnapi_flag="NO_RESULT")), {y:"FindAdapt"})
        bad = dict(pred, log_flag="RECURSION_LIMIT")
        self.assertEqual(a.candidate_seeds(bad), {x:"DNApi"})
        self.assertEqual(a.candidate_seeds(dict(bad, dnapi_flag="NO_RESULT")), {})
        self.assertEqual(a.candidate_seeds(dict(bad, declared=y)), {x:"DNApi", y:"declared"})
        self.assertFalse(a.usable(b"AAAAAAAAAAAA"))

    def test_no_kmers(self):
        with patch.object(a, "iterative_adapter_prediction", side_effect=IndexError("list index out of range")):
            self.assertEqual(a.predict_adapter(Path("."), 10)["dnapi_flag"], "NO_RESULT")

    def test_predict(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ref = MIRNA_PANEL.read_text().splitlines()[1::2]
            rng = random.Random(871)
            row = dict(sample="toy", fastq="toy.fq.gz", reads=8000)
            counts = []
            with gzip.open(root / row["fastq"], "wt") as f:
                for run, n in [(1, 2800), (2, 5200)]:
                    counts.append(dict(sample="toy", instrument="I", run=run, flowcell="F",
                                       lane=2, reads=n))
                    for i in range(n):
                        insert = rng.choice(ref) if i%3 == 0 else "".join(rng.choices("ACTG", k=22))
                        seq = (insert + ADAPTER)[:51]
                        f.write(f"@I:{run}:F:2:4:5:{i}\n{seq}\n+\n{'I'*51}\n")
            write_table(root / "technical_sources.tsv", counts)
            with patch.object(a, "OUT", root), patch.object(sampling, "QC", root), \
                    patch.object(sampling, "RAW", root):
                splits, pred, seeds = a.predict(row)
                with self.assertRaises(FileExistsError):
                    a.predict(row)
            self.assertEqual([s["B"] for s in splits], [700, 1300])
            headers = [{h for h, _, _ in records(root / "toy" / f"{p}.fq.gz")} for p in "ABC"]
            self.assertEqual([len(x) for x in headers], [4000, 2000, 2000])
            self.assertEqual(len(set.union(*headers)), 8000)
            self.assertEqual(pred["DNApi"][:12], ADAPTER[:12])
            self.assertEqual(pred["FindAdapt"][:12], ADAPTER[:12])
            self.assertEqual(pred["log_flag"], "OK")
            self.assertTrue((root / "toy" / "pred.log").exists())
            self.assertEqual(seeds[0]["sources"], "DNApi|FindAdapt")
            self.assertEqual(seeds[0]["anchor"], ADAPTER[5:17])
