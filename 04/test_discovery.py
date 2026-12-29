"""小型格式和集合测试，不用真实样本和集群。"""
import csv
import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from cohort import select
from collect import write
from compare import delta, index, membership
from evidence import losses, query
from prepare import discovery_samples
from readers import Arm, Call, Genome, mirdp2, mirador, shortstack, srnaminer


class TestDiscovery(unittest.TestCase):
    def setUp(self):
        work = TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.d = Path(work.name)

    def genome(self):
        fa = self.d/"g.fa"
        fa.write_text(">ct\nAAAA\nCCGG\nTCTT\n")
        (self.d/"g.fa.fai").write_text("ct\t12\t4\t4\t5\n")
        g = Genome(fa)
        self.addCleanup(g.file.close)
        return g

    def test_selection(self):
        self.assertEqual(select(["X", "Y", "Z"], "Y"), ["X", "Z"])
        self.assertEqual(select(["X"], None), ["X"])
        for names, omit in [(["X"], "X"), (["L", "L"], None), (["Z"], "X")]:
            with self.assertRaises(ValueError):
                select(names, omit)

    def test_released(self):
        file = self.d/"release.tsv"
        (self.d/"Cleandata").mkdir()
        (self.d/"Cleandata/A.clean.fq.gz").write_bytes(b"example")
        write(self.d/"samples.tsv", "sample group replicate fastq",
              [["B","x",1,"b.fq.gz"], ["A","x",2,"a.fq.gz"]])
        write(file, "sample group replicate status clean clean_fastq",
              [["A","x",2,"PASS",40,"Cleandata/A.clean.fq.gz"], ["B","x",1,"FAIL",0,"-"]])
        self.assertEqual([r["sample"] for r in discovery_samples(self.d)], ["A"])
        with self.assertRaises(FileExistsError):
            write(file, "other", [])

    def test_signed_fasta(self):
        genome = self.genome()
        self.assertEqual(genome.get("ct", "+", 4, 10), "ACCGGTC")
        self.assertEqual(genome.get("ct", "-", 4, 10), "GACCGGT")
        with self.assertRaises(ValueError):
            genome.get("ct", "+", 0, 12)
        with self.assertRaises(ValueError):
            genome.verify(Call("ShortStack", "", "x", "ct", "+", Arm(1, 3, "TTT"), None))

    def test_shortstack(self):
        write(self.d/"Results.txt", "Name MIRNA", [["A", "Y"], ["B", "N"]])
        (self.d/"mir.fasta").write_text(">A::ct:1-12(+)\nAAAACCGGTCTT\n"
                                       ">A.mature::ct:1-3(+)\nAAA\n>A.star::ct:10-12(+)\nCTT\n")
        call, = shortstack(self.d)
        self.genome().verify(call)
        self.assertEqual(call.first.seq, "AAA")

    def test_shortstack_wrapped(self):
        write(self.d/"Results.txt", "Name MIRNA", [["other", "N"], ["Z9", "Y"]])
        path = self.d/"mir.fasta"
        text = (">Z9.star::ct:1-3(-)\nU\nUU\n>Z9::ct:1-12(-)\nAA\nGACCG\nGUUUU\n"
                ">Z9.mature::ct:10-12(-)\nAA\nG\n")
        path.write_text(text)
        call, = shortstack(self.d)
        self.genome().verify(call)
        for bad in (text + text, text[:-2], text.split(">Z9.mature")[0],
                    "A\n"+text, text.replace("(-)", "(.)"), text.replace("GACCG", "GAC?G"),
                    text.replace(">Z9.star", ">X.star"), text.replace("U\nUU", "")):
            path.write_text(bad)
            with self.subTest(text=bad), self.assertRaises(ValueError):
                list(shortstack(self.d))

    def test_shortstack_empty(self):
        write(self.d/"Results.txt", "Name MIRNA", [["Q", "N"]])
        self.assertEqual(list(shortstack(self.d)), [])
        (self.d/"mir.fasta").write_text(">Q::ct:1-3(+)\nAAA\n")
        with self.assertRaises(ValueError):
            list(shortstack(self.d))

    def test_mirador_reciprocal(self):
        (self.d/"summary.txt").write_text("Total miRNAs predicted: 2\n")
        (self.d/"finalAnnotatedCandidates.csv").write_text(
            "miR Name,Chr,Strand,miR Position,miR Sequence,Star Position,Star Sequence\n"
            "x,ct,c,1,UUU,10,AAG\ny,ct,c,10,AAG,1,UUU\n")
        a, b = mirador(self.d)
        self.genome().verify(a)
        self.assertEqual(a.duplex(), b.duplex())
        data = index([a, b])
        self.assertEqual(len(data["duplex"]["miRador"]), 1)
        self.assertEqual(len(data["first_site"]["miRador"]), 2)

    def test_mirdp2_both_strands(self):
        g = self.genome()
        folder = self.d/"sample_trimmed"
        folder.mkdir()
        (folder/"progress_log").write_text("end...\n")
        (folder/"sample_trimmed_filter_P_prediction").write_text(
            "ct\t+\tr1\tp1\t4..6\t4..11\tAAC\tAACCGGTC\n"
            "ct\t-\tr2\tp2\t1..3\t1..8\tGTT\tGACCGGTT\n")
        (folder/"sample_trimmed_predictions").write_text(
            "score_star\t1\npri_id\tp1\nmature_query\tr1\nmature_seq\tAAC\npre_seq\tAACCGGTC\n"
            "mature_arm\tfirst\nloop_seq\tCG\nstar_seq\tGTC\n"
            "score_star\t1\npri_id\tp2\nmature_query\tr2\nmature_seq\tGTT\npre_seq\tGACCGGTT\n"
            "mature_arm\tsecond\nloop_seq\tCG\nstar_seq\tGAC\n")
        plus, minus = mirdp2(self.d, "sample", g)
        g.verify(plus)
        g.verify(minus)
        self.assertEqual((plus.first.start, minus.first.start), (3, 3))
        self.assertEqual((plus.second.start, minus.second.start), (8, 8))

    def test_srnaminer(self):
        d = self.d/"miRNA_identification"
        d.mkdir()
        (d/"miRNA_identification.log").write_text("miRNAminer Step 8: Establishing a GFF file [Finish]")
        (d/"miRNA.gff3").write_text(
            "ct\tp\tmiRNA\t1\t3\t.\t+\t.\tID=a-5p-mature;Parent=a-Known;seq=AAA\n"
            "ct\tp\tmiRNA\t10\t12\t.\t+\t.\tID=a-3p-star;Parent=a-Known;seq=CTT\n")
        write(d/"merged.miRNA.list.anno.rename.xls", "miRNA_ID Flag Chr_ID Strand Mature_Seq Star_Seq",
              [["a", "Known", "ct", "+", "AAA", "CTT"]])
        c, = srnaminer(self.d)
        self.genome().verify(c)
        (d/"miRNA_identification.log").write_text("partial")
        with self.assertRaises(ValueError):
            list(srnaminer(self.d))

    def test_sequence_vs_site(self):
        a = Call("miRDeep-P2", "A", "p", "ct", "+", Arm(2, 4, "AAA"), Arm(10, 12, "CTT"))
        b = a._replace(library="B", chrom="ct2")
        c = a._replace(tool="ShortStack", first=a.second, second=a.first)
        data = index([a, b, c])
        self.assertEqual(len(data["first_site"]["miRDeep-P2"]), 2)
        self.assertEqual(len(data["first_sequence"]["miRDeep-P2"]), 1)
        self.assertEqual(membership(data["duplex"], a.duplex()), "ShortStack,miRDeep-P2")
        self.assertEqual(delta({1,2,3}, {2,3,4})[:5], [3,3,2,1,1])
        self.assertEqual(delta(set(), set())[-1], "NA")

    def test_03c_order_and_loss(self):
        source = self.d/"table.gz"
        with gzip.open(source, "wt") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow("id sequence mature_id star_id forward_sources reverse_sources genome_loci "
                            "te_any_loci te_full_loci B C A".split())
            writer.writerow([1,"AAC","","","tRNA/R1","",2,0,0,5,7,10])
        groups = {"A": "D", "B": "D", "C": "L"}
        ann, values = query(source, list(groups), {"AAC"})["AAC"]
        self.assertEqual(ann[-1], "tRNA")
        self.assertEqual(list(values.values()), [10,5,7])
        tags = {"AAC":{"all":"miRador,ShortStack", "without_A":"ShortStack"}}
        row, = losses(tags, {"AAC":values}, groups, ["without_A"])
        self.assertEqual(row[:8], ["A","miRador","AAC",10,12,2,5,1])


if __name__ == "__main__":
    unittest.main()
