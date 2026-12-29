"""03c 小数据测试。无须项目参考和 FASTQ。"""
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import shutil
import subprocess
import unittest

from evidence import Transcript, junctions, plastid_accession, plastid_junctions
from recount import direct_counts


class Positions(unittest.TestCase):
    def test_database_handoff(self):
        with TemporaryDirectory() as d:
            db = Path(d)
            (db/"check").mkdir()
            manifest = db/"check/databases.tsv"
            core = "role\tversion\n" + "".join(f"{role}\tv1\n" for role in
                                              ("mature","star","hairpin","Rfam","tRNA","rRNA"))
            with self.assertRaises(FileNotFoundError):
                plastid_accession(db)
            manifest.write_text(core)
            self.assertIsNone(plastid_accession(db))
            for bad in ("cp_tRNA\tv2\n", "star\tv1\n"):
                manifest.write_text(core + bad)
                with self.assertRaises(ValueError):
                    plastid_accession(db)
            (db/"plastid").mkdir()
            (db/"plastid/plastid.fa").write_text(">cp.2 plant\nAAATTT\n")
            (db/"plastid/loci.tsv").write_text("accession\ncp.2\n")
            manifest.write_text(core + "cp_tRNA\tcp.2\ncp_rRNA\tcp.1\n")
            with self.assertRaisesRegex(ValueError, "版本"):
                plastid_accession(db)
            manifest.write_text(core + "cp_tRNA\tcp.2\ncp_rRNA\tcp.2\n")
            self.assertEqual(plastid_accession(db), "cp.2")

    def test_tail(self):
        ref = Transcript("tRNA", "iMet-CAT", 75, 72)
        self.assertEqual(ref.describe(52, 72), "tRNA:iMet-CAT:internal")
        self.assertEqual(ref.describe(55, 74), "tRNA:iMet-CAT:internal:CCA2")
        self.assertEqual(ref.describe(55, 75), "tRNA:iMet-CAT:3p:CCA3")
        self.assertEqual(Transcript("tRNA", "Ser", 75, 75).describe(55, 75), "tRNA:Ser:3p")
        with self.assertRaises(ValueError):
            ref.describe(0, 72)

    def test_splice(self):
        r = dict(start="101", end="200", intron_from="140", intron_to="130", strand="+")
        self.assertEqual(junctions(r), (29,))
        r["strand"] = "-"
        self.assertEqual(junctions(r), (60,))
        self.assertEqual(plastid_junctions("complement(join(1..10,21..40))", 30), (20,))
        ref = Transcript("cp_tRNA", "Lys", 30, 30, (20,))
        self.assertNotIn("splice", ref.describe(1, 20))
        self.assertIn("splice", ref.describe(2, 21))

    def test_independent_counts(self):
        with TemporaryDirectory() as d:
            fq = Path(d) / "r.fq.gz"
            with gzip.open(fq, "wb") as out:
                out.write(b"@ACCT\nACCT\n+\nACCT\n" * 2 + b"@b\nAGGT\n+\nIIII\n")
            self.assertEqual(direct_counts(fq, {b"ACCT"}, 3), {b"ACCT": 2})
            with self.assertRaises(ValueError):
                direct_counts(fq, {b"ACCT"}, 4)

    def test_te_and_multihits(self):
        compiler = shutil.which("x86_64-conda-linux-gnu-g++") or "g++"
        with TemporaryDirectory() as d:
            d = Path(d)
            program = d / "count"
            subprocess.run([compiler, "-std=c++17", "genome.cpp", "-o", program], check=True)
            (d / "reads.fa").write_text(">1\nAAAA\n>2\nGGGG\n>3\nGATA\n")
            (d / "ref.fai").write_text("c\t22\t0\t22\t23\n")
            (d / "TE.gff").write_text("# intervals\nc\t.\tTE\t2\t5\t.\t+\t.\t.\n"
                                      "c\t.\tTE\t4\t6\t.\t-\t.\t.\n")
            # 1 号两次命中，分别部分与完全覆盖。2 号的起点恰好越过 TE。
            hits = "1\t+\tc\t0\n2\t+\tc\t6\n1\t-\tc\t2\n"
            base = [program, d / "reads.fa", d / "ref.fai"]
            result = subprocess.check_output(base + [d / "TE.gff"], input=hits, text=True)
            self.assertEqual(result.splitlines()[1:], ["1\t1\t1\t2\t1", "2\t1\t0\t0\t0",
                                                       "3\t0\t0\t0\t0"])
            self.assertIn("1\t1\t1\tNA\tNA", subprocess.check_output(base, input=hits, text=True))

class SourceEvidence(unittest.TestCase):
    def test_dual_and_reverse(self):
        from annotate import metrics
        tags = set(metrics(2, 1, 0, "M1", "", {"tRNA", "tRNA/RF00005"}, {"rRNA"},
                           {"tRNA:Asp-GTC:3p:CCA3"}, 0))
        self.assertIn("mature_nc_shared", tags)
        self.assertNotIn("mature_nc_added", tags)
        self.assertIn("TE_and_outside", tags)
        self.assertIn("tRNA_with_added_CCA", tags)
        reverse = set(metrics(0, 0, 0, "M1", "", set(), {"tRNA"}, set(), 0))
        self.assertIn("nc_reverse_only", reverse)
        self.assertNotIn("tRNA", reverse)
        self.assertNotIn("tRNA_with_added_CCA", reverse)

    def test_palindrome(self):
        from annotate import loci
        self.assertEqual(loci("ATAT", 2, 2, "4", "2"), (2, 2, 1))
        self.assertEqual(loci("ATAG", 2, 2, "4", "2"), (4, 4, 2))
        self.assertEqual(loci("ATAG", 0, 0, "NA", "NA"), (0, None, None))

    def test_rfam(self):
        compiler = shutil.which("x86_64-conda-linux-gnu-g++") or "g++"
        with TemporaryDirectory() as d:
            program = Path(d) / "group"
            subprocess.run([compiler, "-std=c++17", "families.cpp", "-o", program], check=True)
            hits = ("1\t+\tRFSEQ0000001|RF00001,RF00002\t7\n"
                    "3\t+\ttRNA0000001\t54\n1\t-\tRFSEQ0000002|RF00001\t2\n"
                    "1\t+\tRFSEQ0000002|RF00001,RF00002\t33\n")
            result = subprocess.check_output([program], input=hits, text=True)
            self.assertEqual(result.splitlines(), ["1\t+\tRF00001,RF00002\t.",
                                                    "3\t+\ttRNA0000001\t54", "1\t-\tRF00001\t."])

    def test_cross_boundary(self):
        from context import region_rows
        idx = {("c", 0): [("c", 990, 1100, "-", "rRNA", "5S", "main", "R1")]}
        rows = list(region_rows(idx, "M", "c", 989, 1009, "-"))
        self.assertEqual(rows[0][-3:], ("same", 0, 1))
        self.assertEqual(list(region_rows(idx, "M", "c", 968, 989, "-")), [])

class Panel(unittest.TestCase):
    def test_outside_vs_zero(self):
        from panel import status
        self.assertEqual(status(17, 18, 30, 0), "OUTSIDE")
        self.assertEqual(status(21, 18, 30, 0), "NOT_DETECTED")
        self.assertEqual(status(18, 18, 30, 1), "OBSERVED")
        with self.assertRaises(ValueError):
            status(17, 18, 30, 1)

    def test_counts_not_pooled(self):
        from panel import compare
        with self.assertRaises(ValueError):
            compare("M", {"a": "1", "b": "0"}, [0, 1], {}, ["a", "b"])
        with self.assertRaises(ValueError):
            compare("M", {"a": "1", "strand": "-"}, [1], {"strand": "+"}, ["a"])
