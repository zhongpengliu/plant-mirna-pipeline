"""11 的独立小数据测试。核对比较限定、优先级、背景及 BH 分母。"""
import unittest
from unittest.mock import patch
from associate import associate, rank, checked_comparisons
import ora


class Integrate(unittest.TestCase):
    def test_empty_vs_missing(self):
        key = dict(comparison="X_vs_Y",sequence_id="m")
        empty = dict(key,T1="0",T2="0",T3="0")
        one = dict(empty,T2="1")
        self.assertEqual(checked_comparisons([], [empty]), ["X_vs_Y"])
        self.assertEqual(checked_comparisons([key], [one]), ["X_vs_Y"])
        for actual,expected in [([], [one]), ([key], [empty]), ([], []), ([], [empty,empty])]:
            with self.assertRaises(ValueError):
                checked_comparisons(actual, expected)

    def test_scope(self):
        pair = dict(sequence_id="mi",gene_id="g",numerator="A",denominator="B",
                    tier="T1",depth_check="KEPT",all_scales="1",role="S1_PRIMARY")
        rec = dict(sequence_id="mi",gene_id="g",evidence="E1",assignment="UNIQUE_QUERY",
                   genomic_bond="b",category=0,U=3,transcript_id="t",position=15)
        data = {"cleavage_candidates.tsv":[rec],"sites.tsv":[dict(pair,genomic_bond="b")],
                "summary.tsv":[dict(group=g) for g in "ABC"],"pairs_by_contrast.tsv":[pair],
                "degradome_evidence.tsv":[dict(rec,group="C",library="c",match="T1"),
                    dict(rec,group="A",library="a",match="T2")]}
        with patch("associate.rows",side_effect=lambda p: data[str(p).split("/")[-1]]):
            row, = associate()
            self.assertEqual((row["evidence"],rank(row)),("E0","P3"))
            data["degradome_evidence.tsv"].append(dict(rec,group="B",library="b",match="T1"))
            row, = associate()
            self.assertEqual((row["library"],rank(row)),("b","P1"))
            self.assertEqual(rank(dict(row,assignment="SHARED_SET")),"P2")
            self.assertEqual(rank(dict(row,stable=0)),"P2")
            self.assertEqual(rank(dict(row,role="S2_SUPPLEMENT")),"P4")

    def test_hypergeom(self):
        bg, fg = set("abcdef"),set("ab")
        terms = {"one":set("abc"), "zero":set("def"), "small":set("ab")}
        out = ora.test_set(bg,terms,fg,{t:t for t in terms})
        self.assertEqual([r["k"] for r in out],[2,0])
        self.assertAlmostEqual(out[0]["p"],3/15)
        self.assertAlmostEqual(out[0]["padj"],6/15)
        self.assertEqual(out[1]["padj"],1)
        self.assertFalse(ora.test_set(bg,terms,bg,{}))
        with self.assertRaises(ValueError):
            ora.test_set(bg,terms,{"z"},{})


if __name__ == "__main__":
    unittest.main()
