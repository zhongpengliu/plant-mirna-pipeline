"""在 03d 目录、Pixi 环境下运行 python -B -m unittest -v。所有输入均为合成小数据。"""
from collections import Counter
from pathlib import Path
import gzip
import sys
import tempfile
import unittest

import numpy as np

from markers import target_info, trace_cores
from count_sources import count_file, location, checks
from compare import profile, comparisons, family_name
from near import within_one


class TestSources(unittest.TestCase):
    def test_header(self):
        self.assertEqual(location("unit:10:x:2:2105:1:6 1:N:0:ACGT+GTAA"),("unit:10:x:2","2105","ACGT+GTAA"))
        self.assertNotEqual(location("u:1:x:2:12:0:0")[0],location("u:1:y:2:12:0:0")[0])
        self.assertEqual(location("SRR123.1 1 length=21"),("UNKNOWN","NA","NA"))

    def test_animal_and_alternatives(self):
        seq="CGAT"*5
        r = ["1",seq,"20","","","","","","","NA","NA","0","0","0","NA","NA"]
        label={seq:{"one","two"}}
        kind, meta = target_info(r,label,{},{},{})
        self.assertEqual((kind,meta[7:10],meta[-1]),("no_reference",[1,0,0],"one,two"))
        for field in [3,4,5,6,9,10,13]:
            t = r.copy()
            t[field]="1"
            self.assertEqual(target_info(t,label,{},{},{})[1][7:10],[0,1,0])

    def test_plant(self):
        r=["1","ATGC"*5,"20","m","s","","","","","NA","NA","1","0","1","NA","NA"]
        self.assertEqual(target_info(r,{},{},{},{})[1][9],1)
        r[14]="1"
        self.assertEqual(target_info(r,{},{},{},{})[1][9],0)

    def test_full_reads(self):
        with tempfile.TemporaryDirectory() as folder:
            fq = Path(folder)/"tiny.fq.gz"
            with gzip.open(fq,"xt") as f:
                for name in ["i:01:a:1:2:0:1","i:01:a:1:3:0:1","i:01:b:1:2:0:1","SRR1"]:
                    print("@"+name, "A"*21,"+","I"*21,sep="\n",file=f)
            totals,counts,tiles,indices,lengths = count_file(fq,{"A"*21:"genome"},{"A"*21:["mature","star"]})
            self.assertEqual(sum(x["clean"] for x in totals.values()),4)
            self.assertEqual(counts["i:01:a:1"]["A"*21],2)
            self.assertEqual(totals["UNKNOWN"]["clean"],1)
            self.assertEqual(len(tiles),4)
            self.assertEqual(len(indices),3)
            self.assertEqual(len(lengths),3)

    def test_wrong_source_is_error(self):
        s={"sample":"s","clean":"2"}
        with self.assertRaises(ValueError):
            checks(s,0,{"X":Counter(clean=2)}, {}, {}, {("s","clean"):2},{"s":{"Y":2}})

    def test_ambiguous_core(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"input.tsv"
            p.write_text("SEQ\tCLADE\tFAMILY_ID\n"+"A"*20+"\tc1\t4\n"+"A"*20+"\tc2\t5\n")
            with self.assertRaises(ValueError):
                trace_cores(p)

    def test_labels(self):
        self.assertEqual(family_name("one-miR-21-5p,two-miR-21a"),"miR-21")
        self.assertEqual(family_name("ab-let-7a,cd-miR-9"),"let-7|miR-9")

    def test_distances_and_zero(self):
        a=np.array([10,21,0])
        self.assertEqual(profile(a,a*10)[4:6],[0,1])
        self.assertEqual(profile(a,0*a)[4:6],["NA","NA"])
        self.assertEqual(profile(a,np.array([0,0,4]))[4],1)
        self.assertEqual(profile(a,a,np.random.default_rng(3)),profile(a,a,np.random.default_rng(3)))

    def test_unknown_not_run(self):
        rows=[{"source":"UNKNOWN","sample":"A"},{"source":"UNKNOWN","sample":"B"}]
        self.assertEqual(list(comparisons(rows,None,{})),[])

    def test_near(self):
        self.assertTrue(within_one("ATGC",{"ATGT"}))
        self.assertFalse(within_one("ATGC",{"AAGT","ATG"}))
