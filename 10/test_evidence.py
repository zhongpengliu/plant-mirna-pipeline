"""10e 的相邻位置、峰强度和候选归属测试。只用合成记录。"""
import unittest
from unittest.mock import patch
from pathlib import Path
from tempfile import TemporaryDirectory
from pare_io import check_library, libraries
from score import match, strength, assignment, checked_sites


class Evidence(unittest.TestCase):
    def test_duplicate_library_file(self):
        with TemporaryDirectory() as tmp:
            a, b = Path(tmp)/"a.fq.gz", Path(tmp)/"b.fq.gz"
            a.touch()
            b.hardlink_to(a)
            rows = [dict(library=p.stem, group="fruit", fastq=str(p), adapter="REMOVED",
                         structure="CONFIRMED", umi="NONE") for p in (a, b)]
            with patch("pare_io.rows", return_value=rows), self.assertRaisesRegex(ValueError, "文库输入重复"):
                libraries()

    def test_library(self):
        record = dict(library="laneX", group="flower", adapter="REMOVED", umi="UNKNOWN", structure="UNCONFIRMED")
        check_library(dict(record, raw="12"),record)
        for field in record:
            with self.subTest(field=field), self.assertRaises(ValueError):
                check_library(dict(record, **{field:"other"}),record)

    def test_reference_and_missing_site(self):
        tx = {"T":dict(transcript_id="t",gene_id="g",chrom="chrZ",strand="-",exons="41-50,10-21")}
        guides = {"m":dict(grade="S2")}
        site = dict(sequence_id="m",grade="S2",gene_id="g",transcript_id="t",tier="T2",
                    anchor="11",genomic_bond="chrZ:-:41>21")
        pair = dict(sequence_id="m",gene_id="g",n_sites="1")
        def check(sites,pairs):
            with patch("score.rows",side_effect=[sites,pairs]):
                return list(checked_sites(tx,guides))
        self.assertEqual(check([site],[pair]),[site])
        self.assertEqual(check([],[]),[])
        for bad in [dict(site,genomic_bond="chrZ:-:41>20"),dict(site,sequence_id="z"),
                    dict(site,gene_id="other"),dict(site,anchor="")]:
            with self.assertRaises(ValueError):
                check([bad],[pair])
        for s,p in [([], [pair]), ([site],[]), ([site],[pair,pair])]:
            with self.assertRaises(ValueError):
                check(s,p)

    def test_exact_anchor(self):
        site = dict(anchor="31", projected_10="31", tier="T1", tools="a;b", intervals="22-42")
        self.assertEqual(match([site],31),("T1","a;b"))
        self.assertEqual(match([site],30)[0],"NEAR_1NT")
        self.assertEqual(match([site],32)[0],"NEAR_1NT")
        self.assertEqual(match([site],40)[0],"REGION_ONLY")
        self.assertEqual(match([site],45)[0],"PARE_ONLY")
        with self.assertRaises(ValueError):
            match([site, site],31)

    def test_unique_peak(self):
        self.assertEqual(strength("T1",0,2,2),"E1")
        self.assertEqual(strength("T2",1,2,2),"E1")
        self.assertEqual(strength("T1",0,2,3),"E2")
        self.assertEqual(strength("T1",3,2,2),"E2")
        self.assertEqual(strength("T1",0,0,2),"E3")
        self.assertEqual(strength("NEAR_1NT",0,200,200),"E3")

    def test_family(self):
        a = {q:dict(families=f) for q,f in zip("abcd",["A","A","","A,B"])}
        self.assertEqual(assignment({"a"},a),"UNIQUE_QUERY")
        self.assertEqual(assignment({"a","b"},a),"SHARED_FAMILY")
        self.assertEqual(assignment({"a","c"},a),"SHARED_SET")
        self.assertEqual(assignment({"a","d"},a),"SHARED_SET")


if __name__ == "__main__":
    unittest.main()
