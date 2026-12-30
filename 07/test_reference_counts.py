"""换样本、编号和顺序，测试参考表与已评分目录的连接。"""
import contextlib
import io
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import audit
import catalog
from full_catalog import TAGS, unique_panel
import quantify
from tables import indexed, table, write
from test_quantification import mini_project


def reference_example():
    mini_project()
    pairs = table("../06/06c/duplex.tsv")
    for d in pairs:
        d.update(origin="prediction",reference_models="")
    pairs[0].update(origin="both",reference_models="Z")
    pairs[1].update(origin="reference",reference_models="Y",duplex_tools="",duplex_tool_count="0")
    Path("../06/06c/duplex.tsv").rename("../06/06c/base.tsv")
    write("../06/06c/duplex.tsv",pairs)
    seqs = indexed("../05/05b/sequences.tsv","sequence_id")
    a = seqs["rA"]["sequence"]
    c = seqs["rC"]["sequence"]
    rows=[]
    for seq,x,y,models in [(a+"T",8,10,""),(a,7,5,"Y,Z"),(c,2,1,"Y,Z"),("G"*20,0,0,"")]:
        r = dict.fromkeys(TAGS,"")
        r.update(taxon="Example",sequence=seq,mature_sources="db",reference_models=models,
                 clean_total=x+y,detected_libraries=int(x>0)+int(y>0),shoot_X=y,root_A=x,
                 genome_loci=2 if x else "NA",nc_types="")
        r["shoot-X"]=r.pop("shoot_X")
        if seq==c:
            r["star_sources"]="other"
        rows.append(r)
    Path("../05/05a").mkdir()
    write("../05/05a/reference.tsv",rows)
    def source(db,selected,role,mature,star):
        return dict(target_taxon="Example",taxon="Example",source=db,version="v1",
                    selected=selected,reason=role,mature=mature,star=star,hairpin=0)
    write("../05/05a/reference_scope.tsv",[source("db",1,"target",4,0),
          source("other",1,"target",0,1),source("X",0,"source_excluded",1,0)])
    records = [dict(taxon="Example",source="db",role="mature",sequence=r["sequence"],selected=1)
               for r in rows]
    records += [dict(taxon="Example",source="other",role="star",sequence=c,selected=1),
                dict(taxon="Example",source="X",role="mature",sequence=seqs["rB"]["sequence"],selected=0)]
    write("../05/05a/reference_scope_records.tsv",records)


class ReferenceCounts(unittest.TestCase):
    def test_full_union(self):
        with TemporaryDirectory() as tmp, contextlib.chdir(tmp), contextlib.redirect_stdout(io.StringIO()):
            Path("07").mkdir()
            with contextlib.chdir("07"):
                reference_example()
                catalog.main()
                quantify.main()
                audit.main()
                f=indexed("07a/sequence_evidence.tsv","sequence_id")
                self.assertEqual(len(f),5)
                self.assertEqual(f["rC"]["reference_role"],"mature_and_star")
                self.assertEqual(f["rA"]["origin"],"both")
                self.assertEqual(f["rA"]["sequence_grade"],"S1")
                self.assertEqual(f["rA"]["prediction_tools"],"miRador")
                self.assertEqual(f["rB"]["sequence_grade"],"S2")
                self.assertEqual(f["rB"]["reference_match"],"outside_scope_mature")
                self.assertEqual(f["rB"]["reference_role"],"none")
                self.assertEqual(table("07a/reference_scope.tsv"),table("../05/05a/reference_scope.tsv"))
                counts=indexed("07b/counts_all.tsv","sequence_id")
                subset=indexed("07b/counts.tsv","sequence_id")
                self.assertEqual(len(subset),3)
                self.assertTrue(all(counts[k]==c for k,c in subset.items()))
                self.assertEqual({(r["sequence_grade"],r["validation_status"],counts[k]["root_A"]) for
                                  k,r in f.items() if k not in subset},{("NA","NOT_SCORED","8"),("NA","NOT_SCORED","0")})
                self.assertEqual(indexed("07c/summary_all.tsv","sample")["root_A"]["all_catalog"],"20")

    def test_scope_disagreement(self):
        for how in ("missing","contradictory","count","empty","source","wrong_reason"):
            with self.subTest(how=how), TemporaryDirectory() as tmp, contextlib.chdir(tmp):
                Path("07").mkdir()
                with contextlib.chdir("07"):
                    reference_example()
                    path = Path("../05/05a/reference_scope.tsv")
                    text = path.read_text()
                    if how=="missing":
                        path.unlink()
                    if how=="contradictory":
                        path.write_text(text.replace("\t1\ttarget","\t0\ttarget",1))
                    if how=="count":
                        path.write_text(text.replace("\t4\t0\t0","\t9\t0\t0"))
                    if how=="empty":
                        path.write_text(text.splitlines()[0]+"\n")
                    if how=="source":
                        panel = Path("../05/05a/reference.tsv")
                        panel.write_text(panel.read_text().replace("\tdb\t","\twrong\t",1))
                    if how=="wrong_reason":
                        path.write_text(text.replace("source_excluded","target"))
                    with self.assertRaises(ValueError):
                        catalog.main()

    def test_missing_panel(self):
        with TemporaryDirectory() as tmp, contextlib.chdir(tmp):
            Path("07").mkdir()
            with contextlib.chdir("07"):
                reference_example()
                Path("../05/05a/reference.tsv").rename("../05/05a/unavailable")
                with self.assertRaises(ValueError):
                    catalog.main()

    def test_mismatched_catalog(self):
        with TemporaryDirectory() as tmp, contextlib.chdir(tmp), contextlib.redirect_stdout(io.StringIO()):
            Path("07").mkdir()
            with contextlib.chdir("07"):
                mini_project()
                catalog.main()
                p=Path("07a/sequence_evidence.tsv")
                p.write_text(p.read_text().replace("\tS1\t","\tS3\t"))
                with self.assertRaises(ValueError):
                    quantify.main()

    def test_duplicate_rows(self):
        self.assertEqual(unique_panel([]),{})
        for rows in [[{"sequence":"AA"}]*2,[{"sequence":""}],[{"sequence":"AUG"}]]:
            with self.assertRaises(ValueError):
                unique_panel(rows)
