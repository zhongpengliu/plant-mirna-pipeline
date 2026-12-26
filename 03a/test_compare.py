"""三种变化必须分开计数。序列相同不能掩盖坐标或 Parent 的改变。"""
from dataclasses import replace
from io import StringIO
from pathlib import Path
import csv
import shutil
import subprocess
import sys
import tempfile
import unittest
from models import read_models
from test_models import MINUS, DNA
from compare import profile, differences


class Comparison(unittest.TestCase):
    def setUp(self):
        self.model = read_models(StringIO(MINUS), {"c": 12})["t"]
        self.ref = profile(self.model, DNA, b"ATGCAATTT")

    def test_cds_shortening_does_not_change_transcript(self):
        m = replace(self.model, cds=[(9, 12, 0), (4, 5, 2)])
        alt = profile(m, DNA, b"ATGCAATTT")
        self.assertEqual(set(differences(self.ref, alt)), {"cds_blocks", "cds_sequence", "protein"})
        self.assertEqual(len(alt.cds), 6)
        with self.assertRaises(ValueError):
            profile(m, DNA, b"ATGCAAATT")

    def test_identical_rna_can_move_between_genes_or_exons(self):
        other_gene = replace(self.model, gene="other")
        alt = profile(other_gene, DNA, self.ref.tx)
        self.assertEqual(differences(self.ref, alt), ["gene"])
        merged = replace(self.model, exons=[(9, 12), (4, 5), (1, 3)])
        self.assertEqual(differences(self.ref, self.ref._replace(model=merged)), ["exon_chain"])

    def test_changed_utr_shifts_coordinates(self):
        m = replace(self.model, exons=[(9, 12), (1, 6)])
        alt = profile(m, DNA, b"ATGCAAATTT")
        self.assertEqual(set(differences(self.ref, alt)), {"exon_chain", "transcript"})

    def test_phase_only_is_not_a_new_rna(self):
        m = replace(self.model, cds=[(9, 12, 1), (1, 5, 0)])
        self.assertEqual(set(differences(self.ref, profile(m, DNA, self.ref.tx))),
                         {"cds_blocks", "phase_only", "protein"})

    def test_pair_summary_and_missing_ids(self):
        from compare import pairwise
        alt = profile(replace(self.model, cds=[(9, 12, 0), (4, 5, 2)]), DNA, self.ref.tx)
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp)
            pairwise({"A": {"t": self.ref, "u": self.ref}, "B": {"t": alt},
                      "C": {"t": self.ref}}, out)
            with (out / "pairs.tsv").open() as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual(len(rows), 3)
            self.assertEqual((rows[0]["left_only"], rows[0]["common"], rows[0]["shorter"]),
                             ("1", "1", "1"))
            self.assertEqual((rows[2]["transcript"], rows[2]["longer"]), ("0", "1"))

    def test_selected_cds_excludes_unselected_isoforms(self):
        from compare import representatives
        alt = profile(replace(self.model, cds=[(9, 12, 0), (4, 5, 2)]), DNA, self.ref.tx)
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp)
            selection = out / "selection.tsv"
            selection.write_text("gene_id\ttranscript_id\tcds_length\ng\tt\t6\n")
            versions = {"A": {"t": self.ref, "u": self.ref}, "B": {"t": alt, "u": alt}}
            representatives(versions, selection, "B", out)
            self.assertEqual((out / "incompatible.tsv").read_text().splitlines()[1].split("\t")[:3],
                             ["A", "g", "t"])
            self.assertEqual(len((out / "incompatible.tsv").read_text().splitlines()), 2)

    def test_fasta_id_and_internal_stops(self):
        from compare import fasta, protein_issues
        with tempfile.TemporaryDirectory() as temp:
            f = Path(temp) / "transcripts.fa"
            f.write_text(">t comment\nAtg\nTaaTGA\n")
            self.assertEqual(fasta(f), {"t": b"ATGTAATGA"})
            self.assertEqual(protein_issues(self.ref._replace(protein="M**")), ["internal_stop"])
            f.write_text(">t\nA\n>t\nC\n")
            with self.assertRaises(ValueError):
                fasta(f)

    @unittest.skipUnless(shutil.which("gffread"), "需 Pixi 环境")
    def test_cli_output_and_no_overwrite(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            ref = root / "01_genome"
            ref.mkdir()
            (root / "g.fa").write_text(">c\nAAATTTGGGCAT\n")
            (ref / "genome.fa").symlink_to(root / "g.fa")
            subprocess.run(["samtools", "faidx", ref / "genome.fa"], check=True)
            (ref / "summary.tsv").write_text("metric\tvalue\nbases\t12\n")
            (root / "reference.toml").write_text('genome="g.fa"\n[annotations]\na="A.gff3"\nb="B.gff3"\n')
            (root / "A.gff3").write_text(MINUS)
            (root / "B.gff3").write_text(MINUS.replace("CDS\t1\t5", "CDS\t4\t5"))
            command = [sys.executable, "-B", Path(__file__).with_name("compare.py")]
            subprocess.run(command, cwd=root, check=True)
            with (root / "02_compare/pairs.tsv").open() as src:
                row = next(csv.DictReader(src, delimiter="\t"))
            self.assertEqual((row["transcript"], row["cds_blocks"]), ("0", "1"))
            again = subprocess.run(command, cwd=root, text=True, capture_output=True)
            self.assertIn("已存在", again.stderr)
