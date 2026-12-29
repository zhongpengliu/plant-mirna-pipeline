"""用临时交付目录验证 02c 到 03c、03d 和 04 的样本身份。"""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from released_samples import released


class TestHandoff(unittest.TestCase):
    def test_raw_identity(self):
        from fastq_io import read_samples
        # 缺失的文件留给 01a 隔离，同一文件的两个名称不能作为生物学重复。
        table = self.root / "samples.tsv"
        self.assertEqual(len(read_samples(table, self.root)), 3)
        (self.root / "x.fq.gz").touch()
        (self.root / "y.fq.gz").hardlink_to(self.root / "x.fq.gz")
        with self.assertRaisesRegex(ValueError, "原始文件重复"):
            read_samples(table, self.root)

    def setUp(self):
        work = TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        source = self.root / "02a_clean/cleandata"
        public = self.root / "Cleandata"
        source.mkdir(parents=True)
        public.mkdir()
        for name in ("bud_12", "leaf-X"):
            fastq = source / f"{name}.clean.fq.gz"
            fastq.write_bytes(b"file identity only")
            (public / fastq.name).symlink_to(Path("../02a_clean/cleandata") / fastq.name)
        (self.root / "samples.tsv").write_text(
            "sample\tgroup\treplicate\tfastq\nbud_12\tA\t1\tx.fq.gz\n"
            "other\tA\t2\ty.fq.gz\nleaf-X\tB\t1\tz.fq.gz\n")
        self.release = self.root / "release.tsv"
        self.good = ("sample\tgroup\treplicate\tstatus\tclean\tclean_fastq\n"
                     "leaf-X\tB\t1\tPASS\t12\tCleandata/leaf-X.clean.fq.gz\n"
                     "bud_12\tA\t1\tPASS\t12\tCleandata/bud_12.clean.fq.gz\n"
                     "other\tA\t2\tFAIL\tNA\t-\n")
        self.release.write_text(self.good)

    def test_reordered_with_failure(self):
        self.assertEqual([r["sample"] for r in released(self.root)], ["leaf-X", "bud_12"])

    def test_bad_handoffs(self):
        for old, new in (("B\t1", "C\t1"), ("A\t2", "A\t1"), ("A\t2", "A\t3"),
                         ("PASS", "PAS"), ("PASS\t12", "PASS\t0"), ("replicate", "group"),
                         ("other\tA\t2\tFAIL\tNA\t-\n", ""), ("FAIL\tNA\t-", "FAIL\tNA\tbad.fq"),
                         ("Cleandata/leaf-X", "Cleandata/bud_12")):
            self.release.write_text(self.good.replace(old, new, 1))
            with self.subTest(change=(old, new)), self.assertRaises(ValueError):
                released(self.root)

    def test_swapped_links_with_equal_counts(self):
        first = self.root / "Cleandata/bud_12.clean.fq.gz"
        second = self.root / "Cleandata/leaf-X.clean.fq.gz"
        saved = first.rename(first.with_suffix(".tmp"))
        second.rename(first)
        saved.rename(second)
        with self.assertRaisesRegex(ValueError, "链接"):
            released(self.root)
