"""miRador 注释更名。合成不同的样本列、顺序和无匹配情况。"""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from sources import mirador_precursors


class TestNames(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.d = Path(temp.name)
        self.fa = self.d/"precursors.fa"
        self.before = self.d/"preAnnotatedCandidates.csv"
        self.after = self.d/"finalAnnotatedCandidates.csv"
        self.header = "miR Name,Chr,Strand,miR Position,miR Sequence,Star Position,Star Sequence,Abun P"
        self.a = "A,ct,w,21,CCC,2,AAA,3"
        self.b = "B,ct,c,23,ACA,5,GGT,7"
        self.fa.write_text(">B\nAC\nTA\n>A\nCT\n")
        self.before.write_text(self.header+"\n"+self.b+"\n"+self.a+"\n")

    def load(self, rows, names):
        self.after.write_text(self.header+",Classification Flag\n"+rows)
        return mirador_precursors(self.d, names)

    def test_annotation(self):
        rows = "new-5p"+self.a[1:]+",label,extra\n"+self.b+",known\n"
        mapping, audit = self.load(rows, ["B","new-5p"])
        self.assertEqual(mapping, {"new-5p":"CT","B":"ACTA"})
        self.assertEqual(audit[1], ("new-5p","A","shared_fields"))
        self.assertEqual(self.load("", []), ({}, []))
        self.assertEqual(self.load(self.a+",x\n", ["A"])[0], {"A":"CT"})

    def test_failures(self):
        for bad, names in [(self.a[:-1]+"9,x\n", ["A"]), ("A,ct\n", ["A"]),
                           ("B"+self.a[1:]+",x\n", ["B"]), (self.a+",x\n", ["Q"]),
                           (self.a+",x\nQ"+self.a[1:]+",x\n", ["A","Q"]),
                           (self.a+",x\nA"+self.b[1:]+",x\n", ["A","A"])]:
            with self.subTest(row=bad), self.assertRaises(ValueError):
                self.load(bad, names)
        self.before.write_text("bad,header\n")
        with self.assertRaises(ValueError):
            self.load("", [])

    def test_direct_only(self):
        self.before.rename(self.d/"unused")
        self.assertEqual(mirador_precursors(self.d, ["A"])[0], {"A":"CT"})
        with self.assertRaises(ValueError):
            mirador_precursors(self.d, ["new-5p"])
