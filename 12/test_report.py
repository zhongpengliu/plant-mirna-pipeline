"""用最小合成表验证跨比较、共享切割键和空结果报告。无需真实数据。"""
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from collections import Counter

sys.path.insert(0, "../09")
from tables import rows, save
from summarize import checked_primary, checked_sites


class ReportTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.work = self.root/"12"
        self.work.mkdir()
        for f in ("summarize.py","build.py","report.in.html","report.js","report.css"):
            (self.work/f).symlink_to(Path(f).resolve())
        (self.root/"09").mkdir()
        (self.root/"09/tables.py").symlink_to(Path("../09/tables.py").resolve())

    def write(self, name, header="id", data=()):
        path = self.root/(name+".tsv")
        path.parent.mkdir(parents=True,exist_ok=True)
        save(path,header,[dict(zip(header.split(),r,strict=True)) for r in data])

    def run_step(self, script):
        subprocess.run([sys.executable,"-B",script],cwd=self.work,check=True,capture_output=True)

    def test_two_contrasts(self):
        self.write("11/11c/S1_primary","sequence_id gene_id priority comparison symbol families call evidence assignment supported_bonds depth_check",
            [("q","g",p,c,"gene","F","UP","E1","UNIQUE_QUERY","b","KEPT")
             for p,c in [("P2","A_vs_B"),("P1","A_vs_C")]])
        self.write("10/10e/degradome_evidence","library group genomic_bond sequence_id evidence",
                   [("x","A","b","q","E1"),("x","A","b","r","E2")])
        self.write("10/10e/cleavage_candidates","genomic_bond sequence_id",[("b","r"),("b","q")])
        self.write("10/10e/cleavage_sites","library group genomic_bond n_records genes n_candidates candidates assignment evidence U",
                   [("y","C","b",0,"g",2,"q;r","SHARED_SET","E0",2),
                    ("x","A","b",2,"g",2,"q;r","SHARED_SET","E1",3)])
        self.write("10/10e/summary","library group observed_bonds records",[("x","A",1,2),("y","C",0,0)])
        self.fill_empty()
        self.run_step("summarize.py")
        pair, = rows(self.work/"12a/primary_pairs.tsv")
        site, = rows(self.work/"12a/observed_sites.tsv")
        self.assertEqual((pair["best_priority"],pair["best_comparison"]),("P1","A_vs_C"))
        self.assertEqual((site["records"],site["U_by_library"]),("2","x=3"))
        self.assertEqual(len(list(rows(self.work/"12a/cleavage_sites.tsv"))),2)
        with self.assertRaises(subprocess.CalledProcessError):
            self.run_step("summarize.py")

    def test_e0_coverage(self):
        libs = {"lib7":{"group":"a"}, "lib2":{"group":"b"}}
        candidates = [dict(genomic_bond=b,sequence_id="m") for b in ("k2","k1")]
        sites = [dict(library=lib,group=meta["group"],genomic_bond=b,n_records="0",
                      n_candidates="1",candidates="m",evidence="E0")
                 for b in ("k1","k2") for lib,meta in libs.items()]
        self.assertEqual(checked_sites(libs,candidates,[],sites),{})
        for broken in ([],sites[1:],sites[1:]+[sites[1]]):
            with self.assertRaises(ValueError):
                checked_sites(libs,candidates,[],broken)
        for change in (dict(evidence="E1"),dict(n_records="1"),dict(library="other"),
                       dict(group="other"),dict(genomic_bond="k3"),dict(candidates="other")):
            with self.assertRaises(ValueError):
                checked_sites(libs,candidates,[],[dict(sites[0],**change)]+sites[1:])

    def fill_empty(self):
        for name in ("07/07a/mirna_sequences","07/07b/counts","08/08c/all","09/09c/pairs",
                     "11/11a/target_annotation","11/11b/enrichment_results",
                     "11/11c/regulatory_network"):
            self.write(name)
        if not (self.root/"10/10e/cleavage_candidates.tsv").exists():
            self.write("10/10e/cleavage_candidates","genomic_bond sequence_id")
        src = self.root/"11/11c/S1_primary.tsv"
        if not src.exists():
            self.write("11/11c/S1_primary","comparison priority sequence_id gene_id")
        (src.parent/"validation_priority.tsv").write_bytes(src.read_bytes())
        counts = Counter((r["comparison"],r["priority"]) for r in rows(src))
        self.write("11/11c/summary","comparison priority pairs",
                   [(c,p,n) for (c,p),n in counts.items()] or [("A_vs_B","P1",0)])

    def test_missing_or_changed_primary(self):
        r = dict(comparison="trial",priority="P2",gene_id="g",sequence_id="m")
        summary = [dict(comparison="trial",priority="P2",pairs="1")]
        for all_rows, subset in [([r],[]),([],[r]),([r],[dict(r,gene_id="bad")]),([r,r],[r])]:
            with self.assertRaises(ValueError):
                checked_primary(all_rows,subset,summary)

    def test_coverage_precedes_unassessed(self):
        self.write("11/11c/S1_primary","sequence_id gene_id priority comparison symbol families call evidence assignment supported_bonds depth_check",
            [("q","g","P3",c,"gene","F","UP",e,"","","") for c,e in [("A_vs_B","NA"),("B_vs_C","E0")]]
            + [("q","other","P3","A_vs_B","","","UP","NA","","","")])
        self.write("10/10e/summary","library group observed_bonds records",[("x","C",0,0)])
        self.write("10/10e/degradome_evidence","library genomic_bond")
        self.write("10/10e/cleavage_sites","library genomic_bond n_records")
        self.fill_empty()
        self.run_step("summarize.py")
        a,b = rows(self.work/"12a/primary_pairs.tsv")
        self.assertEqual((a["best_comparison"],a["evidence"],b["evidence"]),("B_vs_C","E0","NA"))
        self.assertEqual(a["comparisons"],"A_vs_B=P3;B_vs_C=P3")

    def test_empty_hits(self):
        self.fill_empty()
        for f in ("06/06c/duplex","07/07c/summary","08/08c/summary","09/09a/transcripts","09/09a/mirnas",
                  "09/09c/guides","09/09d/summary","10/10e/degradome_evidence","10/10e/cleavage_sites",
                  "11/11b/summary"):
            self.write(f)
        self.write("10/10d/x/lengths","library nt mapped retained",[("x",20,1,2)])
        self.write("10/10e/summary","library group observed_bonds records mapped retained",[("x","A",0,0,1,2)])
        with gzip.open(self.root/"10/10e/tplot.tsv.gz","wt") as f:
            f.write("transcript_id\tlibrary\n")
        self.run_step("summarize.py")
        self.run_step("build.py")
        html = (self.work/"report.html").read_text()
        payload = json.loads(html.split('id="payload" type="application/json">')[1].split("</script>")[0])
        self.assertEqual((payload["primary"],payload["ev"],payload["ora"]),([],[],[]))
        self.assertNotIn("__SCRIPT__",html)
        with self.assertRaises(subprocess.CalledProcessError):
            self.run_step("build.py")
