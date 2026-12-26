"""在 03a 目录运行 python -B -m unittest -v，使用小型人工参考。"""
from io import BytesIO
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
import genome


class ReferenceTests(unittest.TestCase):
    def test_fasta_identity_and_bowtie_mask(self):
        a = genome.sequences(BytesIO(b">a old\nAGtcRy\n>b\nT\n"))
        b = genome.sequences(BytesIO(b">b\nt\n>a\nag\nTCRY\n"))
        c = genome.sequences(BytesIO(b">a\nAGTCNN\n>b\nT\n"))
        self.assertEqual(a, b)
        self.assertNotEqual(a, c)
        self.assertEqual(a["a"].bowtie, c["a"].bowtie)
        with self.assertRaises(ValueError):
            genome.sequences(BytesIO(b">a\nA\n>a other\nC\n"))

    def test_te_bounds(self):
        features = ["##gff-version 2\n", "a\tRM\tsimilarity\t1\t5\t.\t-\t.\trepeat\n"]
        self.assertEqual(genome.check_te(features, {"a": 5}), 1)
        with self.assertRaises(ValueError):
            genome.check_te(features, {"a": 4})

    def test_same_length_genome_swap_is_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            (root / "a.fa").write_text(">a\nAAGT\n")
            (root / "b.fa").write_text(">a\nAATT\n")
            (root / "reference.toml").write_text('genome="a.fa"\ncompare_genomes=["b.fa"]\n')
            result = subprocess.run([sys.executable, "-B", genome.__file__], cwd=d,
                                    capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("b.fa", result.stderr)
            self.assertFalse((root / "01_genome/summary.tsv").exists())

    @unittest.skipUnless(shutil.which("samtools"), "需 Pixi 环境")
    def test_incomplete_prebuilt_index_stops(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            (root / "a.fa").write_text(">chr\nATGT\n")
            (root / "reference.toml").write_text('genome="a.fa"\nbowtie_index="missing"\n')
            command = [sys.executable, "-B", genome.__file__]
            first = subprocess.run(command, cwd=d, capture_output=True, text=True)
            self.assertNotEqual(first.returncode, 0)
            self.assertIn("Bowtie", first.stderr)
            again = subprocess.run(command, cwd=d, capture_output=True, text=True)
            self.assertIn("已存在", again.stderr)
            self.assertFalse((root / "01_genome/summary.tsv").exists())

    @unittest.skipUnless(shutil.which("bowtie-build"), "需 Pixi 环境")
    def test_index_matches_bases_not_just_lengths(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            (root / "a.fa").write_text(">chr description\n" + "ATGC" * 80 + "\n")
            (root / "reference.toml").write_text('genome="a.fa"\n')
            command = [sys.executable, "-B", genome.__file__]
            subprocess.run(command, cwd=root, stdout=subprocess.DEVNULL, check=True)
            self.assertIn("320", (root / "01_genome/summary.tsv").read_text())
            other = root / "other"
            other.mkdir()
            (other / "a.fa").write_text(">chr\n" + "ATGT" * 80 + "\n")
            (other / "reference.toml").write_text('genome="a.fa"\nbowtie_index="../01_genome/genome"\n')
            fail = subprocess.run(command, cwd=other, text=True, capture_output=True)
            self.assertNotEqual(fail.returncode, 0)
            self.assertIn("碱基", fail.stderr)
