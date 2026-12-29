"""两个目录分别生成合成表，核对按记录的跨版本回归。"""
from pathlib import Path
import tempfile
import unittest
from compare_runs import compare, report_rows
import json


class CrossRunTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.a, self.b = [Path(tmp.name) / name for name in ("a", "b")]

    def test_reorder_and_relabel(self):
        header = "sample\tgroup\n"
        for n in (0, 1, 5):
            rows = [f"trial_{i}\tzone_{i % 2}\n" for i in range(n)]
            self.a.write_text(header + "".join(rows))
            self.b.write_text(header + "".join(reversed(rows)))
            self.assertEqual(compare(self.a, self.b), ("MATCH", n, n, 0, 0))
        self.b.write_text(self.b.read_text().replace("trial_1\tzone_1", "trial_1\tzone_0"))
        self.assertEqual(compare(self.a, self.b), ("DIFF", 5, 5, 1, 1))

    def test_duplicates_are_counted(self):
        self.a.write_text("key\nx\ny\ny\n")
        self.b.write_text("key\nx\nx\ny\n")
        self.assertEqual(compare(self.a, self.b), ("DIFF", 3, 3, 1, 1))

    def test_record_renumbering_and_wrong_link(self):
        head = "library\trecord_id\tposition\tevidence\tU\n"
        for folder, code in ((self.a, "90"), (self.b, "10")):
            folder.mkdir()
            (folder/"degradome_evidence.tsv").write_text(head + f"lib\t{code}\t27\tE1\t6\n")
            (folder/"validation_priority.tsv").write_text(head + f"lib\t{code}\t27\tE1\t6\n")
        a, b = [folder/"validation_priority.tsv" for folder in (self.a, self.b)]
        self.assertEqual(compare(a, b)[0], "ID_ONLY")
        b.write_text(head + "lib\t90\t27\tE1\t6\n")
        with self.assertRaises(ValueError):
            compare(a, b)
        for f in self.b.iterdir():
            f.write_text(head + "lib\t10\t28\tE1\t6\n")
        self.assertEqual(compare(a, b)[0], "DIFF")

    def test_missing_linked_and_invalid(self):
        self.assertEqual(compare(self.a/"nested", self.b/"nested", optional=True)[0], "NOT_EVALUATED")
        with self.assertRaises(ValueError):
            compare(self.a, self.b, optional=True)
        with self.assertRaises(FileNotFoundError):
            compare(self.a, self.b)
        self.b.symlink_to(self.a)
        with self.assertRaises(FileNotFoundError):
            compare(self.a, self.b, optional=True)
        self.a.write_text("id\n")
        with self.assertRaises(ValueError):
            compare(self.a, self.b)
        other = self.a.with_name("c")
        for text in ("", "id\tid\n", "id\tkey\nx\n", "wrong\n"):
            other.write_text(text)
            with self.assertRaises(ValueError):
                compare(self.a, other)

    def test_html_tied_to_run(self):
        out = self.a / "12a"
        out.mkdir(parents=True)
        for table in ("primary_pairs", "degradome_evidence", "observed_sites",
                      "regulatory_network", "enrichment_results", "term_drivers"):
            (out / (table+".tsv")).write_text("id\n")
        page = self.a / "report.html"
        with self.assertRaises(FileNotFoundError):
            report_rows(page)
        data = {k: [] for k in ("primary", "ev", "obs", "net", "ora", "drivers")}
        page.write_text('<html><script id="payload" type="application/json">' +
                        json.dumps(data) + '</script></html>')
        self.assertEqual(report_rows(page), 0)
        (out / "primary_pairs.tsv").write_text("id\nchanged\n")
        with self.assertRaises(ValueError):
            report_rows(page)
