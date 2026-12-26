"""05 小型测试。临时参考完全合成，不需要真实样本。"""
from itertools import permutations
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from grouping import differences, partition, relation
from integrate import te_bases
from records import Arm, Genome, Pair, pair
from sources import mirador_interval, verify
from windows import check_window, offsets, window


def example(a):
    return Pair("chr", "+", Arm(a, a+3, "AAAA"), Arm(60, 63, "GCTA"))


class TestConsensus(unittest.TestCase):
    def test_non_transitive(self):
        for items in permutations(map(example, [15, 16, 17])):
            blocks, conflict, _ = partition({p: (1, 80) for p in items})
            self.assertEqual(blocks, [(example(i),) for i in (15, 16, 17)])
            self.assertEqual(set(conflict.values()), {"C0001"})
            self.assertEqual(set(conflict), set(items))

    def test_pair_order_and_labels(self):
        a = example(15)
        b = example(16)
        c = b._replace(chrom="other")
        d = Pair("chr", "-", b.p3, b.p5)
        blocks, _, _ = partition({p: (1,80) for p in [b,c,a,d]})
        self.assertEqual(blocks, [(a,b), (d,), (c,)])
        self.assertEqual(differences(a,b), (1,1,0,0))
        r = dict(chrom="chr", strand="-", a_start=16, a_end=19, a_seq="AAAA",
                 b_start=60, b_end=63, b_seq="GCUA")
        self.assertEqual(pair(r, "a", "b"), pair(r, "b", "a"))
        self.assertEqual(pair(r, "a", "b"), d)

    def test_alternative_partners(self):
        a = example(15)
        b = Pair("chr", "+", a.p3, Arm(100,103,"AACC"))
        self.assertEqual(relation(a,b), "opposite_arm_exact")
        self.assertEqual(relation(a,b._replace(p5=Arm(61,63,"CTA"))), "opposite_arm_overlap")
        self.assertEqual(relation(a,example(17)), "one_arm_exact")
        self.assertEqual(len(partition({a:(1,70), b:(50,120)})[0]), 2)

    def test_flanks(self):
        p = example(15)
        self.assertEqual(window(p,(9,65)), (5,73))
        self.assertEqual(window(p,(1,78)), (1,78))
        self.assertEqual(window(p,(9,65)), window(p,(8,68)))

    def test_negative_reference(self):
        with TemporaryDirectory() as folder:
            path = Path(folder)/"ref.fa"
            seq = "C"*14+"AAAA"+"C"*41+"GCTA"+"C"*17
            path.write_text(">chr\n"+seq[:40]+"\n"+seq[40:]+"\n")
            Path(str(path)+".fai").write_text("chr\t80\t5\t40\t41\n")
            g = Genome(path)
            self.addCleanup(g.file.close)
            p = Pair("chr","-",Arm(60,63,"TAGC"),Arm(15,18,"TTTT"))
            pre = mirador_interval(p,seq[5:75],g)
            self.assertEqual(pre[2:4], (6,75))
            verify(p,pre,g)
            self.assertEqual(offsets(p,1,80), [17,62])
            self.assertEqual(check_window(g,p,1,80)[1], "")
            self.assertEqual(check_window(g,p,0,80)[1], "contig_edge")
            self.assertEqual(check_window(g,p,15,63)[1], "shorter_than_50")
            many = p._replace(p5=Arm(66,69,"GGGG"))
            self.assertEqual(check_window(g,many,1,80)[1], "repeated_arm_in_hairpin")
            with self.assertRaises(ValueError):
                verify(p, pre[:4]+("A"*70,),g)

    def test_te_union(self):
        with TemporaryDirectory() as folder:
            path = Path(folder)/"TE.gff"
            self.assertIsNone(te_bases([example(15)],path))
            path.write_text("chr\ta\tb\t10\t16\t.\nchr\ta\tb\t16\t17\t.\n")
            self.assertEqual(te_bases([example(15)],path)["chr"], {15,16,17})


if __name__ == "__main__":
    unittest.main()
