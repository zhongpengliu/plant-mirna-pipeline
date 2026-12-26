"""合成标签与坐标的边界检查，不依赖物种或真实结果。"""
import unittest
from io import StringIO
from locate import classify, position, prepare_tx, observed_forms
from pare_io import genomic


class Placement(unittest.TestCase):
    def test_exons(self):
        for strand,exons in [("+","10-19,100-119"),("-","100-119,10-19")]:
            x = dict(chrom="c",gene_id="g",strand=strand,exons=exons,length="30")
            tx = prepare_tx(x)
            for p in range(1,31):
                (_,right),(left,_) = position(tx,p)
                self.assertEqual(right,genomic(x,p))
                self.assertEqual(left,genomic(x,p-1) if p>1 else None)

    def test_assignment(self):
        self.assertEqual(classify({10:{(9,"g")}}),"unique")
        self.assertEqual(classify({10:{(None,"g")}}),"uncertain_bond")
        self.assertEqual(classify({10:{(9,"g"),(2,"g")}}),"uncertain_bond")
        self.assertEqual(classify({10:{(9,"g")},25:{(24,"g")}}),"multi_end")
        self.assertEqual(classify({10:{(9,"g"),(9,"h")}}),"multi_gene")

    def test_tag_groups(self):
        hit = "tag1_x12\t+\t{}\t0\tAAA\tIII\t3\t\n"
        s = StringIO("".join(hit.format(t) for t in "ABCD"))
        (_,seq,n,hits), = list(observed_forms(s))
        self.assertEqual(n,12)
        self.assertEqual(len(hits),4)
        self.assertEqual(len(list(observed_forms(StringIO(hit.format("A"))))[0][3]),1)
        with self.assertRaises(ValueError):
            list(observed_forms(StringIO(hit.format("A")*2)))
        with self.assertRaises(ValueError):
            list(observed_forms(StringIO(hit.format("A").replace("\t+\t","\t-\t"))))


if __name__ == "__main__":
    unittest.main()
