"""11 的独立小数据测试。核对比较限定、优先级、背景及 BH 分母。"""
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from associate import associate, rank, checked_comparisons, check_associations, DE, PAIRS
from checks import check_design, checked_cleavage, read_mrna, rows as original_rows
import ora


class Integrate(unittest.TestCase):
    def test_empty_vs_missing(self):
        key = dict.fromkeys((DE+" "+PAIRS).split(),"")
        key.update(comparison="X_vs_Y",sequence_id="m",gene_id="g",tier="T2",
                   grade="S1",call="UP",status="OK",role="S1_SINGLE",background="0")
        empty = dict(key,T1="0",T2="0",T3="0")
        one = dict(empty,T2="1")
        with patch("associate.rows",return_value=[]):
            self.assertEqual(checked_comparisons([], [empty]), ["X_vs_Y"])
        with patch("associate.rows",return_value=[key]):
            self.assertEqual(checked_comparisons([key], [one]), ["X_vs_Y"])
            for actual,expected in [([], [one]), ([key], [empty]), ([], []), ([], [empty,empty]),
                                    ([dict(key,tier="T1")],[one]),([dict(key,call="DOWN")],[one]),
                                    ([dict(key,gene_id="wrong")],[one])]:
                with self.assertRaises(ValueError):
                    checked_comparisons(actual, expected)

    def test_role_background_and_duplicate_prediction(self):
        pair = dict.fromkeys((DE+" "+PAIRS).split(),"")
        pair.update(comparison="X_vs_Z",sequence_id="mi",gene_id="gene",tier="T1",
                    grade="S1",call="NS",status="OK",role="CATALOG",background="1")
        guide = dict(pair,T1="1",T2="0",T3="0")
        with patch("associate.rows",return_value=[pair]):
            checked_comparisons([pair],[guide])
            for bad in (dict(pair,role="S1_PRIMARY"),dict(pair,background="0")):
                with self.assertRaisesRegex(ValueError,"分层或背景"):
                    checked_comparisons([bad],[guide])
        with patch("associate.rows",return_value=[pair,pair]), self.assertRaisesRegex(ValueError,"09c"):
            checked_comparisons([pair],[guide])

    def test_association_replay(self):
        shared = dict(sequence_id="m",gene_id="g",tier="T1",all_scales="0",depth_check="KEPT")
        pairs = [dict(shared,comparison=a+"_vs_"+b,numerator=a,denominator=b)
                 for a,b in (("A","B"),("B","C"),("C","D"))]
        hit = dict(sequence_id="m",gene_id="g",match="T1",group="A",evidence="E1",category="0",
                   assignment="UNIQUE_QUERY",genomic_bond="b",transcript_id="t",position="5",record_id="1")
        peaks = [dict(hit,library="first",U="9"),dict(hit,library="second",U="4")]
        with patch("associate.rows",return_value=pairs):
            expected = list(associate(peaks,{"A","B"},set()))
            other = next(associate(peaks[1:],{"A","B"},set()))
        first, no_peak, no_library = [{k:str(v) for k,v in r.items()} for r in expected]
        check_associations([no_library,first,no_peak],expected)
        for bad in (dict(first,stable="1"),dict(no_peak,evidence="NA"),dict(no_library,evidence="E0"),
                    {k:str(v) for k,v in other.items()}):
            data = [bad if x["comparison"]==bad["comparison"] else x for x in (first,no_peak,no_library)]
            with self.assertRaises(ValueError):
                check_associations(data,expected)

    def test_scope(self):
        pair = dict(sequence_id="mi",gene_id="g",numerator="A",denominator="B",
                    tier="T1",depth_check="KEPT",all_scales="1",role="S1_PRIMARY")
        rec = dict(sequence_id="mi",gene_id="g",evidence="E1",assignment="UNIQUE_QUERY",
                   genomic_bond="b",category=0,U=3,transcript_id="t",position=15)
        evidence = [dict(rec,group="C",library="c",match="T1"),dict(rec,group="A",library="a",match="T2")]
        with patch("associate.rows",return_value=[pair]):
            row, = associate(evidence,{"C"},set())
            self.assertEqual(row["evidence"],"NA")
            row, = associate(evidence,{"A","C"},set())
            self.assertEqual((row["evidence"],rank(row)),("E0","P3"))
            evidence.append(dict(rec,group="B",library="b",match="T1"))
            row, = associate(evidence,{"B","A","C"},{("mi","g")})
            self.assertEqual((row["library"],rank(row)),("b","P1"))
            self.assertEqual(rank(dict(row,assignment="SHARED_SET")),"P2")
            self.assertEqual(rank(dict(row,stable=0)),"P2")
            self.assertEqual(rank(dict(row,role="S2_SUPPLEMENT")),"P4")

    def test_partial_groups_and_missing_query(self):
        samples = [dict(sample=str(i),group=g) for i,g in enumerate(("X","Z","Y"))]
        c = dict(comparison="leaf",numerator="X",denominator="Y")
        q = dict(sequence_id="mi",grade="S1",scope="TEST")
        with patch("checks.rows",side_effect=[samples,[c]]):
            groups = check_design({"mi":q},[dict(c,**q)])
        for guides in [[],[dict(c,**q),dict(c,**q)],[dict(c,numerator="Z",**q)]]:
            with patch("checks.rows",side_effect=[samples,[c]]), self.assertRaises(ValueError):
                check_design({"mi":q},guides)
        z = dict(library="z2",group="Z",adapter="REMOVED",umi="NONE",structure="CONFIRMED",records="0")
        with patch("checks.rows",side_effect=[[z],[z],[],[],[]]):
            self.assertEqual(checked_cleavage({"mi":q},groups)[1],{"Z"})
        for libs,summary in [([z],[]),([z],[dict(z,group="Y")]),([z],[dict(z,records="1")]),
                             ([dict(z,group="Typo")],[dict(z,group="Typo")])]:
            with patch("checks.rows",side_effect=[libs,summary,[],[],[]]), self.assertRaises(ValueError):
                checked_cleavage({"mi":q},groups)

    def test_missing_competitor_and_changed_bond(self):
        lib = dict(library="Z",group="root",adapter="REMOVED",umi="NONE",structure="CONFIRMED",records="1")
        guide = dict(grade="S1",sequence="ACGT",scope="TEST",families="")
        site = dict(transcript_id="tx",gene_id="g",anchor="4",genomic_bond="b",tier="T1")
        sites = [dict(site,sequence_id=q) for q in ("m","n")]
        candidates = [dict(r,**guide,competitors=q,assignment="SHARED_SET") for r,q in zip(sites,("n","m"))]
        hit = dict(sites[0],**lib,grade="S1",position="4",match="T1",record_id="1",duplex="ACGU / .... / TGCA",
                   candidates="m;n",assignment="SHARED_SET")
        def check(rows,records):
            with patch("checks.rows",side_effect=[[lib],[lib],sites,records,rows]):
                return checked_cleavage({"m":guide,"n":guide},{"root"})
        self.assertFalse(check(candidates,[hit])[3])
        for bad in [dict(hit,genomic_bond="other"),dict(hit,group="other"),dict(hit,duplex="UUUU"),
                    dict(hit,assignment="UNIQUE_QUERY")]:
            with self.assertRaises(ValueError):
                check(candidates,[bad])
        with self.assertRaises(ValueError):
            check(candidates[:1],[hit])
        with self.assertRaises(ValueError):
            check([candidates[0],dict(candidates[1],assignment="UNIQUE_QUERY")],[hit])

    def test_optional_mrna(self):
        guides = [dict(comparison="Contrast",numerator="A",denominator="B")]
        header = "comparison\tnumerator\tdenominator\tgene_id\tcall\tmatches_design\tsource\n"
        row = "Contrast\tA\tB\tgene\tDOWN\tYES\tref\n"
        with TemporaryDirectory() as name, patch("checks.rows",side_effect=lambda path:
                [{"gene_id":"gene"}] if str(path).endswith("transcripts.tsv") else original_rows(path)):
            p = Path(name)/"matched_mrna.tsv"
            self.assertEqual(read_mrna(guides,p),{})
            p.write_text(header+row)
            self.assertEqual(len(read_mrna(guides,p)),1)
            for bad in ["",header,header+row+row,header+row.replace("gene","unknown"),header+row.replace("A","B")]:
                p.write_text(bad)
                with self.assertRaises(ValueError):
                    read_mrna(guides,p)
            broken = Path(name)/"broken.tsv"
            broken.symlink_to("missing.tsv")
            with self.assertRaises(FileNotFoundError):
                read_mrna(guides,broken)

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
