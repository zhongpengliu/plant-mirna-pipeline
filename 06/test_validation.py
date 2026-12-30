"""通用规则的小型测试。只在临时目录生成模拟输入，不依赖真实样本。"""
from collections import defaultdict
from contextlib import chdir
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from genomic import support
from boundaries import resolve
from grade import choose, dominant, grade, main as grade_inputs, te_class
from homology import distance, nearest, seeds
from order_check import audit_counts, inferred
from prepare import prepare
from processing import ends, intervals, metrics, official_side, qualifies
from tables import table, write


class Validation(unittest.TestCase):
    def test_overhang(self):
        bp = [0]*26
        for i in range(1,9):
            bp[i] = 24-i
            bp[24-i] = i
        self.assertEqual(inferred(1,10,bp),(16,25))
        self.assertEqual(inferred(16,25,bp),(1,10))
        self.assertIsNone(inferred(10,15,bp))

    def test_invalid_direction(self):
        with TemporaryDirectory() as tmp, chdir(tmp):
            for p in ("06a/inputs","06b","optional/order/mirscore"):
                Path(p).mkdir(parents=True)
            write("06a/inputs/libraries.tsv",[dict(library="A",sample="leaf"),dict(library="B",sample="root")])
            write("06b/libraries.tsv",[dict(mirscore_id="x",sample=s,box_5p=7,box_3p=4,all_reads=14,
                    read_result="NOT_SCORED") for s in ("leaf","root")])
            path = Path("optional/order/mirscore/reads.csv")
            with path.open("x") as f:
                f.write("miRNA,library,mReads,msReads,allReads,result\nx,A,4,7,14,Pass\n")
            scores = {"x":dict(result="Fail",flags="Hairpin structure invalid")}
            with self.assertRaises(ValueError):
                audit_counts(scores)
            with path.open("a") as f:
                f.write("x,B,4,7,14,Pass\n")
            self.assertEqual(audit_counts({"x":dict(result="Pass",flags="NA")}),{})

    def test_ends(self):
        c = ends({(10, 30): 20, (14, 28): 10, (9, 31): 7, (80, 99): 3},
                 {"5p": (10, 30), "3p": (80, 100)})
        m = metrics(c)
        self.assertEqual((c["box_5p"], m["near_5p"], m["exact_5p"]), (37, 27, 20))
        self.assertEqual((m["p1"], m["strict"], m["p0"], m["exact_both"]), (75, 1, 50, 0))
        self.assertFalse(qualifies(8, 1, 9))
        self.assertFalse(qualifies(10, 0, 10))
        self.assertFalse(qualifies(74998, 1, 100000))  # 74.999% 不能按展示值放行

    def test_strand_and_swap(self):
        w = {"5p_pos":"2", "3p_pos":"9", "submitted_end":"110", "5p_id":"X", "3p_id":"Y"}
        d = {"strand":"-", "5p_start":"107", "5p_end":"109", "5p_seq":"ACT", "5p_id":"X",
             "3p_start":"101", "3p_end":"102", "3p_seq":"TG", "3p_id":"Y"}
        precursor = "AACTAAAATGA"
        arms = intervals(w, d, precursor)
        score = dict(mStart="9",mStop="10",msStart="2",msStop="4",mSeq="UG",msSeq="ACU",precSeq=precursor)
        self.assertEqual(official_side(score, d, arms, precursor), "3p")

    def test_shared_reads(self):
        opts = {"x":{"5p":(80,100)}, "y":{"5p":(81,101)}}
        n = support({(80,100):7, (79,100):3}, opts, "-")
        self.assertEqual((n["x"]["shared"],n["x"]["exclusive"],n["x"]["start_5p"]), (7,3,10))
        self.assertEqual((n["y"]["shared"],n["y"]["exclusive"],n["y"]["start_5p"]), (7,0,0))

    def test_rank(self):
        ws = [dict(result=r, strict_n=n, median_p1=p, mirscore_id=k)
              for k,r,n,p in [("first","Fail",6,98), ("short","Pass",1,100),
                              ("B","Pass",2,80), ("A","Pass",2,80)]]
        self.assertEqual(choose(ws)["mirscore_id"], "A")

    def test_two_boundaries(self):
        x = dict(duplex_id="x", result="Pass", exact_n=2, long_review=0, strand="-")
        y = dict(duplex_id="y", result="Pass", exact_n=1, long_review=0, strand="-")
        self.assertEqual(resolve([x, y]), ("one_replicated", "x"))
        x["5p_end"], y["5p_end"], y["exact_n"] = 59, 60, 2
        self.assertEqual(resolve([x, y]), ("multiple_5prime", ""))
        x["long_review"] = y["long_review"] = 1
        self.assertEqual(resolve([x, y]), ("unresolved", ""))

    def test_biological_votes(self):
        data = [dict(exact_5p=a, exact_3p=b) for a,b in [(999,1),(2,5),(1,4),(4,4)]]
        self.assertEqual(dominant(data)[0], "3p")
        self.assertEqual(dominant(data[:2])[0], "")

    def test_te_and_grade(self):
        row = dict(result="Pass", long_review=0, strict_n=2, exact_n=2, stable=1, dominant="5p",
                   dominant_nt=21, window_length=110, window_sensitive=0, anchored_n=2, placed_n=2,
                   preferred="x", duplex_id="x", conflict_id="")
        row.update({"5p_nc":"", "3p_nc":"", "5p_seq":"C"*21, "3p_seq":"A"*24,
                    "5p_TE_nt":"21", "3p_TE_nt":"24"})
        self.assertEqual(te_class(row), "both_full")
        self.assertEqual(grade(row)[0], "Tier1")
        self.assertEqual(grade(dict(row,anchored_n=0))[0],"Tier2")
        self.assertEqual(grade(dict(row,window_sensitive=1))[0],"Tier2")
        self.assertEqual(grade(dict(row,dominant_nt=24,long_review=1,strict_n=5,
                                   exact_n=5,placed_n=5,anchored_n=5))[0],"Tier2")
        self.assertEqual(grade(dict(row,result="Fail"))[0],"Tier3")
        self.assertEqual(grade(dict(row,result="NOT_SCORED"))[0],"NOT_SCORED")
        row["5p_TE_nt"]="NA"
        self.assertEqual(te_class(row), "not_assessed")

    def test_homology(self):
        query = "AAAAAGTTTTTTAAAAGCCCC"
        ref = {"R1":query[:-1]+"A", "R2":query[:-1]+"T"}
        index = defaultdict(set)
        for k,seq in ref.items():
            for seed in seeds(seq):
                index[seed].add(k)
        self.assertEqual(nearest(query,ref,{},index), ("similar",1,["R1","R2"]))
        self.assertEqual(distance(query,query[1:]), (1,0))

    def test_other_project(self):
        with TemporaryDirectory() as tmp, chdir(tmp):
            for directory in ("04/inputs/reads", "04/predictions/all", "05/05c", "06"):
                Path(directory).mkdir(parents=True)
            samples = [dict(sample=n,group="leaf",clean=1) for n in ("leaf-A","leaf-B")]
            for r in samples:
                (Path("04/inputs/reads")/(r["sample"]+"_trimmed.fq")).write_text("@x\nACGT\n+\nIIII\n")
            write("04/inputs/samples.tsv",samples)
            write("04/predictions/all/libraries.tsv",samples)
            write("05/05c/id_map.tsv",[{"mirscore_id":"hp1","5p_pos":2,"3p_pos":9}])
            Path("05/05c/hairpin.fa").write_text(">hp1\nAACTAAAATGA\n")
            Path("05/05c/mature.fa").write_text(">hp1-5p\nACT\n>hp1-3p\nTG\n")
            with chdir("06"):
                reads = Path("../04/inputs/reads")
                b = reads/"leaf-B_trimmed.fq"
                original = b.rename(reads/"independent.fq")
                b.symlink_to("leaf-A_trimmed.fq")
                with self.assertRaisesRegex(ValueError, "同一份 FASTQ"):
                    prepare()
                b.unlink()
                original.rename(b)
                prepare()
                self.assertEqual(len(table("06a/inputs/libraries.tsv")),2)
                with self.assertRaises(FileExistsError):
                    prepare()

    def test_window_identity(self):
        with TemporaryDirectory() as tmp, chdir(tmp):
            for directory in ("05/05b", "06/06a/inputs", "06/06b"):
                Path(directory).mkdir(parents=True)
            pair = dict(duplex_id="d", locus_id="l", chrom="scaf", strand="-")
            w = dict(mirscore_id="w", **pair)
            sample = dict(sample="001", group="01")
            write("05/05b/sequences.tsv", [dict(sequence_id="q")])
            write("05/05b/duplex.tsv", [pair])
            write("05/05b/loci.tsv", [pair])
            write("06/06a/inputs/libraries.tsv", [sample])
            write("06/06a/inputs/id_map.tsv", [w])
            write("06/06b/windows.tsv", [w])
            write("06/06b/genomic.tsv", [dict(pair, **sample)])
            write("06/06b/libraries.tsv", [dict(w, sample="001", group="1")])
            with chdir("06"), self.assertRaisesRegex(ValueError, "分组"):
                grade_inputs()


if __name__ == "__main__":
    unittest.main()
