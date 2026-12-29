"""合成输出只替代 GS 的解码结果。真实 PDF 需另用锁定环境验证。"""
import csv
import io
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from xml.etree import ElementTree as ET

from check_structures import check_structures


class TestStructures(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.run = self.root / "run"
        self.folder = self.run / "strucVis"
        self.folder.mkdir(parents=True)
        self.report = self.root / "checked.tsv"
        self.labels = {}
        self.page = b"P5\n# test\n2 1\n255\n\xff\x00"
        gs = patch("check_structures.ghostscript", side_effect=self.decode)
        gs.start()
        self.addCleanup(gs.stop)
        self.enterContext(redirect_stdout(io.StringIO()))

    def decode(self, pdf, device, *options):
        if device == "pgmraw":
            return self.page
        page = ET.Element("page")
        for c in self.labels[pdf.name]:
            ET.SubElement(page, "char", c=c)
        return ET.tostring(page)

    def prepare(self, names=("x_9",)):
        rows = ["Name\tMIRNA\tChrom\tStart\tEnd\tStrand", "other\tN\tct\t1\t6\t+"]
        gff = ["ct\tS\tlocus\t1\t6\t.\t+\t.\tID=other"]
        seqs = []
        for i, name in enumerate(names):
            strand, direction = ("-", "minus") if i % 2 else ("+", "plus")
            start = 11 + 10*i
            loc = f"ct:{start}-{start+5} {direction}"
            rows.append(f"{name}\tY\tct\t{start}\t{start+5}\t{strand}")
            gff.append(f"ct\tS\tMIRNA_hairpin\t{start}\t{start+5}\t.\t{strand}\t.\tID={name};MIRNA=Y")
            arms = ["GTT", "ACG"] if i % 2 else ["ACG", "GTT"]
            for suffix, offset, seq in [("", 0, "ACGGTT"), (".mature", 0, arms[0]), (".star", 3, arms[1])]:
                a = start+offset
                seqs.append(f">{name}{suffix}::ct:{a}-{a+len(seq)-1}({strand})\n{seq}\n")
            (self.folder / (name+".txt")).write_text(
                f"Genome: g\nAlignments: b\nLocation: {loc}\nPDF file name: p\n"
                f"Locus Name: {name}\nACGGUU\n(....) (-5.0)\n")
            pdf = self.folder / (name+".ps.pdf")
            pdf.write_bytes(b"%PDF-1.5\n%%EOF\n")
            self.labels[pdf.name] = f"Location: {loc}Name: {name}5’ACGGUU"
        (self.run / "Results.txt").write_text("\n".join(rows)+"\n")
        (self.run / "Results.gff3").write_text("\n".join(gff[::-1])+"\n")
        if seqs:
            (self.run / "mir.fasta").write_text("".join(reversed(seqs)))

    def test_reordered_mixed_strands_and_no_overwrite(self):
        self.prepare(("z", "unit-4", "q"))
        check_structures(self.run, self.report)
        with self.report.open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual({r["locus"] for r in rows if r["status"]=="PASS"}, {"z", "unit-4", "q"})
        with self.assertRaises(FileExistsError):
            check_structures(self.run, self.report)

    def test_no_y_is_valid_but_stale_plot_is_not(self):
        self.prepare(())
        self.folder.rmdir()
        check_structures(self.run)
        self.folder.mkdir()
        (self.folder / "stale.pdf").touch()
        self.assertRaises(ValueError, check_structures, self.run)

    def test_missing_empty_truncated_and_extra(self):
        self.prepare()
        pdf = self.folder / "x_9.ps.pdf"
        good = pdf.read_bytes()
        pdf.unlink()
        self.assertRaises(ValueError, check_structures, self.run)
        for blob in (b"", b"%PDF-1.7\n", b"%!PS\n%%EOF"):
            pdf.write_bytes(blob)
            self.assertRaises(ValueError, check_structures, self.run)
        pdf.write_bytes(good)
        (self.folder / "other.ps.pdf").touch()
        self.assertRaises(ValueError, check_structures, self.run)

    def test_blank_legend_only_wrong_base_label_or_strand(self):
        self.prepare()
        p = "x_9.ps.pdf"
        text = self.labels[p]
        for bad in ("", text[:-6], text[:-1]+"A", text.replace("x_9","x_8"), text.replace("plus","minus")):
            self.labels[p] = bad
            self.assertRaises(ValueError, check_structures, self.run)
        self.labels[p] = text
        self.page = b"P5\n2 1\n255\n\xff\xff"
        self.assertRaises(ValueError, check_structures, self.run)

    def test_mismatched_text_and_duplicate_hairpin(self):
        self.prepare()
        path = self.folder / "x_9.txt"
        original = path.read_text()
        for bad in ("", original.replace("ACGGUU","ACGGUA"), original.replace("plus","minus"),
                    original.replace("(....)", "(...."), original.replace("(....)", ")....("),
                    original.replace("(....)", "(.....")):
            path.write_text(bad)
            self.assertRaises(ValueError, check_structures, self.run)
        path.write_text(original)
        gff = self.run / "Results.gff3"
        gff.write_text(gff.read_text()*2)
        self.assertRaises(ValueError, check_structures, self.run)

    def test_corrupt_one_reports_all_and_decoder_failure(self):
        self.prepare(("a", "b"))
        (self.folder / "b.txt").unlink()
        self.assertRaises(ValueError, check_structures, self.run, self.report)
        with self.report.open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual([(r["locus"], r["status"]) for r in rows], [("a","PASS"), ("b","FAIL")])

    def test_missing_decoder_or_invalid_render(self):
        self.prepare()
        with patch("check_structures.ghostscript", side_effect=OSError("GS unavailable")):
            self.assertRaises(ValueError, check_structures, self.run)
        self.page = b"P5\n2 1\n255\n\xff"
        self.assertRaises(ValueError, check_structures, self.run)

    def test_arm_sequence_mismatch(self):
        self.prepare(("forward", "backward"))
        path = self.run / "mir.fasta"
        path.write_text(path.read_text().replace("\nGTT\n", "\nTTC\n", 1))
        self.assertRaisesRegex(ValueError, "臂坐标或碱基", check_structures, self.run)

    def test_reference_missing_or_disagreeing(self):
        self.prepare()
        gff = self.run / "Results.gff3"
        gff.write_text(gff.read_text().replace("ID=x_9", "ID=x_8"))
        self.assertRaises(ValueError, check_structures, self.run)
        self.prepare()
        (self.run / "mir.fasta").unlink()
        self.assertRaises(FileNotFoundError, check_structures, self.run)
