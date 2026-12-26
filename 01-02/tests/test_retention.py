"""用微型 FASTQ 运行真实 Cutadapt 和独立核验，覆盖文库分支及错误输入。"""
import importlib
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import dnaio

trim = importlib.import_module("02a_clean")
audit = importlib.import_module("02c_retention")
AD = "CGAATCAGGTCCATTCCAGTC"


class RetentionTest(unittest.TestCase):
    def test_read_length_and_mode(self):
        trim.check_mode("fixed_adapter", 38)
        trim.check_mode("fixed_adapter_4N", 46)
        trim.check_mode("adapter_removed", 18)
        for mode, length in [("fixed_adapter", 37), ("fixed_adapter_4N", 45), ("unknown", 51), ("umi", 51)]:
            with self.assertRaises(ValueError):
                trim.check_mode(mode, length)

    def check_library(self, mode):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            # 长度端点、0 nt、含 N、Q23 和 Q24。4N 与固定接头使用低 Q，不应影响插入。
            sequences = ["T"*k for k in [17, 18, 21, 22, 24, 30, 31]] + ["T"*20+"N", "T"*22, "T"*22]
            if mode != "adapter_removed":
                sequences.append("")
            with dnaio.open(folder/"raw.fq.gz", mode="w") as output:
                for i, seq in enumerate(sequences):
                    q = {8: "8", 9: "9"}.get(i, "I") * len(seq)
                    if mode == "fixed_adapter_4N":
                        seq, q = "ACGT"+seq+"AGTA", "####"+q+"####"
                    if mode != "adapter_removed":
                        seq, q = seq+AD, q+"#"*len(AD)
                    output.write(dnaio.SequenceRecord(f"inst:1:fc:2:11:2:{i}", seq, q))
            row = dict(sample="toy", group="Z", fastq="raw.fq.gz", reads=len(sequences),
                       adapter_3p=AD if mode != "adapter_removed" else "-", decision="known", structure_01b="NA")
            with patch.multiple(trim, RAW=folder, TRIMMED=folder, CLEAN=folder, REPORTS=folder, MODE=mode):
                result = trim.clean(row)
            self.assertEqual((result["clean"], result["fail_N"], result["fail_AER"]), (6, 1, 1))
            self.assertEqual((folder/"toy.adapter.fq.gz").exists(), mode != "adapter_removed")
            self.assertEqual(result["adapter_reads"] == "NA", mode == "adapter_removed")
            with dnaio.open(folder/"toy.clean.fq.gz") as reads:
                kept = list(reads)
            self.assertEqual([len(r) for r in kept], [18,21,22,24,30,22])
            self.assertEqual(kept[3].sequence, "T"*24)
            result["fastq"] = "raw.fq.gz"
            with patch.multiple(audit, RAW=folder, TRIMMED=folder, CLEAN=folder):
                tables = audit.audit(result, 22)
                summary = tables["summary"][0]
                self.assertEqual(summary["zero_nt"], int(mode != "adapter_removed"))
                self.assertEqual(summary["short_nonzero"], 1)
                self.assertEqual(summary["probe_hits"], "NA" if mode == "adapter_removed" else 0)
                sizes = {r["length"]:r["retention_pct"] for r in tables["length_retention"]}
                self.assertEqual([sizes[k] for k in (21,22,23,24)], [50,66.6666667,"NA",100])
                cycles = [r["reads"] for r in tables["cycle_quality"]
                          if r["source"]=="all" and r["stage"]=="clean" and r["cycle"]==22]
                self.assertEqual(sum(cycles), 10)
                # 数量与长度不变，破坏某条质量值也必须被发现。
                kept[0].qualities = "J"*len(kept[0])
                with dnaio.open(folder/"toy.clean.fq.gz", mode="w") as out:
                    for record in kept:
                        out.write(record)
                with self.assertRaisesRegex(ValueError, "最终序列或质量"):
                    audit.audit(result)

    def test_plain(self):
        self.check_library("fixed_adapter")

    def test_four_n(self):
        self.check_library("fixed_adapter_4N")

    def test_removed(self):
        self.check_library("adapter_removed")
