"""仅使用临时合成数据，检查长度边界、接头匹配和整条过滤。"""
import gzip
import importlib
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import dnaio

trim = importlib.import_module("02a_clean")
ADAPTER = "CGAATCAGGTCCATTCCAGTC"


class TestClean(unittest.TestCase):
    def test_cutadapt(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            # 插入长度、接头可见段、插入中特殊碱基、特殊质量值位置。
            cases = [(k, ADAPTER, False, 0) for k in (0, 17, 18, 21, 22, 24, 30, 31)]
            cases += [(21, "", False, 0), (22, ADAPTER[:7], False, 0),
                      (22, ADAPTER[:8], False, 0), (22, ADAPTER, True, 0),
                      (22, ADAPTER, False, 22), (24, ADAPTER, False, 22),
                      (24, "T"+ADAPTER[1:], False, 0),
                      (21, ADAPTER[:9]+ADAPTER[10:], False, 0),
                      (22, ADAPTER[:9]+"A"+ADAPTER[9:], False, 0)]
            fastq = path / "synthetic.fq.gz"
            with gzip.open(fastq, "wt") as out:
                for i, (k, tail, has_n, pos) in enumerate(cases):
                    insert = "T"*k if not has_n else "T"*(k-1)+"N"
                    q = "I"*k if not pos else "I"*(pos-1)+"#"+"I"*(k-pos)
                    # 低质量接头不进入 RNA 的 AER。
                    out.write(f"@r{i}\n{insert}{tail}\n+\n{q}{'#'*len(tail)}\n")
            row = dict(sample="toy", group="Z", adapter_3p=ADAPTER, fastq=fastq.name,
                       reads=len(cases), decision="known", structure_01b="NA")
            with patch.multiple(trim, RAW=path, TRIMMED=path, CLEAN=path, REPORTS=path, MODE="fixed_adapter"):
                r = trim.clean(row)
            self.assertEqual([r[k] for k in ("untrimmed", "too_short", "too_long", "fail_N", "fail_AER", "clean")],
                             [2, 2, 1, 1, 2, 9])
            with dnaio.open(path/"toy.clean.fq.gz") as reads:
                self.assertEqual([(x.name, len(x)) for x in reads],
                                 [("r2",18), ("r3",21), ("r4",22), ("r5",24), ("r6",30), ("r10",22),
                                  ("r14",24), ("r15",21), ("r16",22)])
