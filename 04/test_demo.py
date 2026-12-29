"""模拟两组已整理的结果，检查比较、重叠统计和独立的 03c 支持查询。"""
import gzip
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from collect import save_calls, write
from readers import Arm, Call, table


class TestExample(unittest.TestCase):
    def test_compare_and_lookup(self):
        here = Path(__file__).resolve().parent
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)/"04"
            (root/"inputs").mkdir(parents=True)
            write(root/"inputs/samples.tsv", "sample group clean", [["A","G",6],["B","G",10]])
            a = Call("miRDeep-P2","A","1","chr1","+",Arm(1,3,"AAA"),Arm(7,9,"CGT"))
            b = Call("ShortStack","","s","chr1","+",Arm(7,9,"CGT"),Arm(1,3,"AAA"))
            c = Call("sRNAminer","","n","chr2","-",Arm(2,4,"AAC"),Arm(10,12,"GCT"))
            for group, rows, libraries in [("all",[a,b,c],["A","B"]), ("without_A",[b],["B"])]:
                out = root/"predictions"/group
                out.mkdir(parents=True)
                write(out/"libraries.tsv", "sample clean", [[s,6 if s=="A" else 10] for s in libraries])
                save_calls(out, rows)

            def run(command, *args):
                return subprocess.run([sys.executable, "-B", str(here/command), *args],
                                      cwd=root, capture_output=True, text=True)

            done = run("compare.py", "--omit", "A")
            self.assertEqual(done.returncode, 0, done.stderr)
            rows = list(table(root/"comparison/duplex.tsv"))
            self.assertEqual(len(rows), 2)
            self.assertEqual(rows[0]["all"], "ShortStack,miRDeep-P2")
            self.assertEqual(rows[0]["without_A"], "ShortStack")
            self.assertEqual(rows[0]["right_seq"], "CGT")
            self.assertNotEqual(run("compare.py", "--omit", "A").returncode, 0)
            self.assertEqual(rows, list(table(root/"comparison/duplex.tsv")))

            source = root.parent/"03c/annotation"
            source.mkdir(parents=True)
            summary = source/"summary.tsv"
            write(summary, "sample metric reads", [["ALL","clean",16],["B","clean",6],["A","clean",10]])
            self.assertIn("Clean 总数不一致", run("evidence.py").stderr)
            self.assertFalse((root/"evidence").exists())
            summary.write_text("sample\tmetric\treads\nALL\tclean\t16\nB\tclean\t10\nA\tclean\t6\n")
            with gzip.open(source/"sources.tsv.gz","wt") as f:
                f.write("id\tsequence\tmature_id\tstar_id\tforward_sources\treverse_sources\t"
                        "genome_loci\tte_any_loci\tte_full_loci\tB\tA\n")
                f.write("1\tAAA\t\t\t\t\t1\t0\t0\t7\t3\n2\tAAC\t\t\t\t\t1\t0\t0\t3\t3\n")
            write(root/"panel.tsv", "name sequence", [["test","AAC"],["other","TTT"]])
            done = run("evidence.py", "--panel", "panel.tsv")
            self.assertEqual(done.returncode, 0, done.stderr)
            lost = {r["sequence"]: r for r in table(root/"evidence/lost_support.tsv")
                    if r["tool"] == "Union"}
            self.assertEqual(set(lost), {"AAC", "GCT"})
            self.assertEqual(lost["AAC"]["other_reads"], "3")
            self.assertEqual(lost["GCT"]["omitted_reads"], "0")
            panel = list(table(root/"evidence/panel.tsv"))
            self.assertEqual([r["clean_total"] for r in panel], ["6", "0"])


if __name__ == "__main__":
    unittest.main()
