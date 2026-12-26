"""仅用合成输入验证回归比较器，不能只比较 reads 数量。"""
import gzip
import tempfile
import unittest
from pathlib import Path

from compare import compare_fastq, normalized


class TestComparison(unittest.TestCase):
    def test_fastq_content(self):
        with tempfile.TemporaryDirectory() as tmp:
            a, b = Path(tmp)/"a.gz", Path(tmp)/"b.gz"
            r1 = b"@a 1:N:0:X\nGT\n+\nIQ\n"
            r2 = b"@b 1:N:0:X\nGT\n+\nIJ\n"
            data = r1+r2
            a.write_bytes(gzip.compress(data, compresslevel=1))
            b.write_bytes(gzip.compress(data, compresslevel=8))
            self.assertEqual(compare_fastq(a,b,2)["status"], "PASS")
            self.assertEqual(compare_fastq(a,b,3)["status"], "FAIL")
            for altered in (r1, r2+r1, data.replace(b"@a",b"@c"), data.replace(b"GT",b"AT"),
                            data.replace(b"IQ",b"II"), data.replace(b"0:X",b"0:Y")):
                b.write_bytes(gzip.compress(altered))
                diff = compare_fastq(a,b,2)
                self.assertEqual(diff["status"], "FAIL")
                self.assertIsInstance(diff["first_diff_byte"], int)

    def test_matching_scope(self):
        row = dict(sample="x", mode="fixed_adapter", decision="reviewed_fixed_only", clean=800)
        new = dict(row,decision="auto_fixed_bc")
        f = "02a_clean/cleaning.tsv"
        self.assertNotEqual(normalized([row], f), normalized([new], f))
        self.assertNotEqual(normalized([row], f), normalized([dict(new, clean=801)], f))
        self.assertNotEqual(normalized([row], f), normalized([dict(new, mode="adapter_removed")], f))
        self.assertNotEqual(normalized([row,row], f), normalized([new], f))

    def test_only_new_evidence_can_differ(self):
        from compare import diagnostic_changes
        path = "01b_prediction/predictions.tsv"
        old = [dict(sample="X", DNApi="ACGT")]
        new = [dict(sample="X", DNApi="ACGT", FindAdapt="ACGT", phase3="0")]
        self.assertEqual(normalized(old, path), normalized(new, path))
        self.assertEqual(len(list(diagnostic_changes(path, old, new))), 2)
        self.assertNotEqual(normalized(old, path), normalized([dict(new[0],DNApi="CGTA")], path))
        old = [dict(sample="X", status="PASS", reason="-", clean="110")]
        new = [dict(sample="X", status="FAIL", reason="TEST", clean="110")]
        self.assertNotEqual(normalized(old, "release.tsv"), normalized(new, "release.tsv"))
