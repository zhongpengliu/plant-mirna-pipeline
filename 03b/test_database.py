"""在空的临时目录验证关键边界。python -B -m unittest -v"""
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import io
import tarfile
import unittest
import xml.etree.ElementTree as ET

import mirna
import rfam
from check import matches, query_index
from common import fasta, table, write_unique
from plastid import extract
from rrna import best_hmm, evaluate, read_barrnap
from sequence import fai, fetch, revcomp
from trna import splice, structures, with_cca


class DatabaseTest(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name)

    def put(self, name, data):
        path = self.path / name
        path.write_text(data)
        return path

    def test_unique_and_no_overwrite(self):
        seq = self.put("in.fa", ">name description\nau\ngg\n>other\nATGG\n")
        path = self.path / "out.fa"
        ids = write_unique(path, "M", (s for _, s in fasta(seq)))
        self.assertEqual(ids, {"ATGG": "M0000001"})
        with self.assertRaises(FileExistsError):
            write_unique(path, "M", ["ACT"])
        self.assertEqual(next(fasta(path))[1], "ATGG")

    def test_mirbase_links(self):
        config = {
            "species": self.put("species", "prefix\torganism\tclade\nx\tGenus one\tViridiplantae\ny\tOther\tMetazoa\n"),
            "mature": self.put("mat", ">x-miR2-5p MIMAT1 Genus one RNA\nCAT\n"
                                     ">x-miR3 MIMAT2 Genus one RNA\nTTT\n>y-miR2 MIMAT3 Other\nCAT\n"),
            "hairpin": self.put("pre", ">x-MIR2-1 MI1 Genus one RNA\nGCATC\n"
                                      ">x-MIR2-2 MI2 Genus one RNA\nACATG\n>x-MIR3 MI3 Genus one RNA\nACATG\n")}
        issues = []
        records = list(mirna.read_mirbase(config, issues, Counter()))
        self.assertEqual(len(records), 5)
        self.assertEqual(records[-2].precursor, "MI1,MI2")
        self.assertEqual(records[-1].link, "unresolved")
        self.assertEqual(len(issues), 1)

    def test_pmiren_archive(self):
        header = "PmiREN_ID\tSpecies\tmiRNA_Family\tmiRNA_Mature\tMature_Seq\tmiRNA_Star\tStar_Seq\tPrecursor_Seq\n"
        rows = ("P1\tPlant A\tF1\tX1\tACA\tX1*\tTCG\tACATCG\n"
                "P2\tPlant B\tF2\tX1\tACA\tn.a.\t-\t-\n"
                "P3\tPlant C\tF3\tX2\t214\tX2*\tACT\tACT\n"
                "P4\tNonplant\tF4\tX3\tGTG\tX3*\tACA\tGTGACA\n")
        path = self.path / "archive.tar.gz"
        data = (header + rows).encode("utf-8")
        with tarfile.open(path, "w:gz") as archive:
            item = tarfile.TarInfo("FTP_download/miRNA_info/Plant/Plant_basicinfo.tsv")
            item.size = len(data)
            archive.addfile(item, io.BytesIO(data))
        cfg = {"archive": path, "exclude": ["Nonplant"]}
        issues = []
        entries = list(mirna.read_pmiren(cfg, issues, Counter()))
        self.assertEqual([x.accession for x in entries], ["P1", "P1", "P1", "P2"])
        self.assertEqual(entries[-1].link, "no_precursor")
        self.assertEqual(issues[0][1], "P3")

    def test_mirbase_multiple_products(self):
        c = {"species": self.put("sp", "prefix\torganism\tclade\nx\tPlant\tViridiplantae\n"),
             "hairpin": self.put("hp", ">x-MIR1 MI1 Plant\nGCATC\n"),
             "mature": self.put("m", ">x-miR1.1-5p A Plant\nCAT\n>x-miR1-3p.2 B Plant\nGCA\n"
                                ">x-miR1-5p.3 C Plant\nTTA\n")}
        entries = list(mirna.read_mirbase(c, [], Counter()))
        self.assertEqual([r.precursor for r in entries], ["MI1", "MI1", "MI1", ""])

    def test_rfam_multiple_labels(self):
        fam = self.put("families", "RF01\t4\tGene; snRNA; snoRNA; CD-box;\nRF02\t2\tGene; tRNA;\n")
        seq = self.put("lib", ">RF01;sno,RF02;tRNA\nacgu\n>RF01;sno\nACGN\n")
        out = self.path / "rfam"
        rfam.build({"fasta": seq, "families": fam}, out)
        self.assertEqual(next(fasta(out / "rfam.fa.gz")), ("RFSEQ0000001|RF01,RF02", "ACGT"))
        self.assertEqual(next(table(out / "families.tsv"))["class"], "snoRNA")
        with self.assertRaises(FileExistsError):
            rfam.build({"fasta": seq, "families": fam}, out)

    def test_strand_wrapping(self):
        genome = self.put("g.fa", ">chr\nACGT\nTTCA\nAA\n")
        self.put("g.fa.fai", "chr\t10\t5\t4\t5\n")
        index = fai(genome)
        with genome.open("rb") as data:
            self.assertEqual(fetch(data, index, "chr", 3, 9, "+"), "GTTTCAA")
            self.assertEqual(fetch(data, index, "chr", 3, 9, "-"), "TTGAAAC")
            with self.assertRaises(ValueError):
                fetch(data, index, "chr", 0, 7, "+")
        self.assertEqual(revcomp("RYSWKMBDHVN"), "NBDHVKMWSRY")

    def test_intron_and_cca(self):
        seq = "AAAACCCGGT"
        self.assertEqual(splice(seq, 1, 10, "+", 3, 4, [(1, 2), (5, 10)]), "AACCCGGT")
        self.assertEqual(splice(seq, 1, 10, "-", 4, 3, [(5, 10), (1, 2)]), "AAAACCGT")
        with self.assertRaises(ValueError):
            splice(seq, 1, 10, "-", 4, 3, [(1, 10)])

    def test_acceptor_stem_and_cca(self):
        path = self.put("test.ss", "a (1-5)\nSeq: GGCCA\nStr: >><<.\n\n"
                        "b (1-8)\nSeq: GGCCACCA\nStr: >><<....\n")
        predictions = structures(path)
        self.assertEqual(predictions, {"a": ("GGCCA", 1), "b": ("GGCCACCA", 4)})
        self.assertEqual(with_cca(*predictions["a"]), "GGCCACCA")
        self.assertEqual(with_cca(*predictions["b"]), "GGCCACCA")
        self.assertEqual(with_cca("TGG", 1), "TGGCCA")

    def test_organelle_reverse_join(self):
        feature = ET.fromstring("<GBFeature>" + "".join(
            f"<GBInterval><GBInterval_from>{i}</GBInterval_from><GBInterval_to>{j}</GBInterval_to>"
            '<GBInterval_iscomp value="true"/><GBInterval_accession>ACC</GBInterval_accession></GBInterval>'
            for i, j in [(8, 7), (3, 1)]) + "</GBFeature>")
        self.assertEqual(extract(feature, "AACGTACG", "ACC"), "CGGTT")

    def test_rRNA_concordance(self):
        path = self.put("euk.gff3", "c\tb\trRNA\t1\t120\t.\t-\t.\tName=5S_rRNA;product=5S\n"
                       "c\tb\trRNA\t1\t30\t.\t+\t.\tName=5S_rRNA;product=5S (partial)\n")
        groups = read_barrnap(path)
        self.assertEqual(best_hmm(groups["c", "-", "5S"], 1, 120), (True, 1, 1, 120))
        self.assertEqual(best_hmm(groups["c", "+", "5S"], 1, 120), (False, .25, 1, 30))
        self.assertEqual(evaluate("no", .90, 1.1, True, .80, "ACT"), "supported")
        self.assertIn("length", evaluate("no", 1, .7, True, 1, "ACT"))
        self.assertIn("ambiguous", evaluate("no", 1, 1, True, 1, "ACN"))
        self.assertIn("incomplete_model", evaluate("5'", 1, 1, True, 1, "ACT"))

    def test_overlap_requires_entire_sequence(self):
        query = {"mi": "ACGGTTAATTCCA", "ambiguous": "NACGGTTAAATTC"}
        index = query_index(query)
        self.assertEqual(list(matches("AACGGTTAATTCCG", index)), [])
        self.assertEqual(list(matches("AACGGTTAATTCCA", index)), [("mi", "+", 2, 14)])
        self.assertEqual(list(matches("G" + revcomp(query["mi"]), index)), [("mi", "-", 2, 14)])
        self.assertEqual(list(matches(query["ambiguous"], index)), [])


if __name__ == "__main__":
    unittest.main()
