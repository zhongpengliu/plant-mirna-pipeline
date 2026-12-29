"""在临时目录检查可选家族库，不读项目数据。"""
from pathlib import Path
import tempfile
import unittest
from genome import check_te, repeat_reference, te_path


class RepeatInputs(unittest.TestCase):
    def test_repeat_handoff(self):
        with tempfile.TemporaryDirectory() as root:
            out = Path(root)
            summary, te = out / "summary.tsv", out / "TE.gff"
            summary.write_text("metric\tvalue\nte_intervals\tNA\n")
            self.assertIsNone(te_path(out))
            target = out / "intervals.gff"
            te.symlink_to(target)
            with self.assertRaisesRegex(ValueError, "未登记"):
                te_path(out)
            summary.write_text("metric\tvalue\nte_intervals\t1\n")
            with self.assertRaisesRegex(ValueError, "缺失"):
                te_path(out)
            target.write_text("ctg\t.\trepeat\t1\t3\t.\t-\t.\t.\n")
            self.assertTrue(te_path(out).samefile(target))
            with self.assertRaisesRegex(ValueError, "FASTA"):
                check_te([target.read_text(), "##FASTA\n"], {"ctg": 3})

    def test_optional_and_matching_paths(self):
        with tempfile.TemporaryDirectory() as root:
            out = Path(root)
            gff, fasta = out / "regions.gff", out / "library.fa"
            gff.write_text("scaffoldA\tRM\tsimilarity\t1\t6\t.\t+\t.\tTarget=R1 1 6\n")
            fasta.write_text(">R1#DNA/hAT\nTTTGGC\n")
            self.assertEqual(repeat_reference({}, out, {}), "NA")
            with self.assertRaises(ValueError):
                repeat_reference({"repeat_families":fasta}, out, {})
            config = {"te":gff, "repeat_families":fasta}
            self.assertEqual(repeat_reference(config, out, {"scaffoldA":6}), 1)
            self.assertTrue((out/"TE.gff").samefile(gff))
            self.assertTrue((out/"repeat_families.fa").samefile(fasta))
            with self.assertRaises(FileExistsError):
                repeat_reference(config, out, {"scaffoldA":6})

    def test_swapped_input(self):
        with tempfile.TemporaryDirectory() as root:
            out = Path(root)
            gff = out / "regions.gff"
            gff.write_text("B\t.\trepeat\t1\t3\t.\t-\t.\t.\n")
            with self.assertRaisesRegex(ValueError, "FASTA"):
                repeat_reference({"te":gff, "repeat_families":gff}, out, {"B":5})
