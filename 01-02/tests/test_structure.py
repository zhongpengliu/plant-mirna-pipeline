"""已知间隔和计数，验证主参考、平票、混合及参考匹配分母。"""
from pathlib import Path
import tempfile
import unittest

from structure import reference_gaps, strength, structure_call

REFS = (b"AGCGTCTAAGCATGCTG", b"GCGATACCATCGGTGGA", b"GAACCTCTATCGAGGAC", b"AACCGGTTAACCGAACA")


def measure(rows):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "ref.fa"
        path.write_bytes(b"".join(b">ref%d\n%s\n" % (i, x) for i,x in enumerate(REFS)))
        hits = []
        for ref, left, right, n in rows:
            insert = b"T"*left + REFS[ref] + b"C"*right
            hits.extend([(insert+b"GGTACC", b"I"*60, len(insert), ())]*n)
        return reference_gaps(hits, 0, path)


class Structure(unittest.TestCase):
    def test_empty(self):
        gap = measure([])
        self.assertEqual(strength(gap), "SPARSE")
        self.assertEqual((gap["ref_reads"], gap["mode_pct"]), (0, "NA"))

    def test_top_ref_flip(self):
        result = measure([(0,0,0,72),(1,0,1,36),(2,0,0,4),(3,0,0,6)])
        self.assertEqual(result["strength"],"ZERO_GAP")
        self.assertEqual(result["drop_top"],"0/1")
        self.assertEqual(structure_call(result,result,"PASS"), ("FAIL","DOMINANT_REFERENCE_CONFLICT"))

    def test_mixed_4n(self):
        rows = [(ref,0,0,40) for ref in range(3)] + [(0,4,4,12),(1,4,4,18)]
        a = measure(rows)
        self.assertEqual((a["zero_reads"],a["four_reads"],a["four_refs"]), (120,30,2))
        self.assertEqual(structure_call(a,a,"PASS")[1],"MIXED_0_4_GAPS")

    def test_ties_and_order(self):
        rows = [(i,0,0,20) for i in (0,1)] + [(i,0,1,20) for i in (2,3)]
        a,b = measure(rows),measure(reversed(rows))
        self.assertEqual(a,b)
        self.assertEqual(structure_call(a,b,"PASS")[0],"FAIL")
