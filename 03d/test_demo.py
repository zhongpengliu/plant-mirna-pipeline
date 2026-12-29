"""极小端到端检查。模拟两个样本和一条未放行记录，不需要本批数据。"""
import gzip
import unittest
from contextlib import chdir
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

import compare
import count_sources
from markers import table

HEADER = "id sequence length mature_id star_id forward_sources reverse_sources forward_features reverse_features cp_plus cp_minus genome_plus genome_minus genome_loci te_any_loci te_full_loci S1 S2"


class TestDemo(unittest.TestCase):
    def test_tiny(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            up, db, ann = root/"01-02", root/"03b", root/"03c/annotation"
            for d in [up/"02c_retention",up/"Cleandata",db,ann,root/"03d"]:
                d.mkdir(parents=True)
            plant, animal = "AGCT"*5, "GTTG"*5
            (db/"database.toml").write_text('[mirbase]\nmature="ref.fa"\nspecies="species.tsv"\n')
            (db/"species.tsv").write_text("prefix\torganism\tclade\nz\tExample animal\tMetazoa\n")
            (db/"ref.fa").write_text(f">z-miR-1 M1 Example animal test\n{animal}\n")
            (up/"samples.tsv").write_text("sample\tgroup\treplicate\tfastq\n"
                       "S2\tB\t1\tb.fq.gz\nS3\tA\t2\tmissing.fq.gz\nS1\tA\t1\ta.fq.gz\n")
            (up/"release.tsv").write_text("sample\tgroup\treplicate\tstatus\tclean\tclean_fastq\n"
                       "S1\tA\t1\tPASS\t3\tCleandata/S1.clean.fq.gz\n"
                       "S2\tB\t1\tPASS\t1\tCleandata/S2.clean.fq.gz\nS3\tA\t2\tFAIL\tNA\t-\n")
            (up/"02c_retention/read_fates.tsv").write_text("sample\tsource\tresult\treads\n"
                "S1\ti:1:a:1\tclean\t2\nS1\ti:1:b:1\tclean\t1\nS2\tUNKNOWN:UNKNOWN:UNKNOWN:UNKNOWN\tclean\t1\n")
            (ann/"summary.tsv").write_text("sample\tmetric\treads\nS1\tclean\t3\nS1\tgenome\t2\n"
                "S1\tmature_exact\t2\nS1\tno_exact_reference\t1\nS2\tclean\t1\nS2\tgenome\t1\nS2\tmature_exact\t1\n")
            with gzip.open(ann/"sources.tsv.gz","wt") as f:
                print(HEADER.replace(" ","\t"),file=f)
                print(1,plant,20,"M1","","","","","","NA","NA",1,0,1,"NA","NA",2,1,sep="\t",file=f)
                print(2,animal,20,"","","","","","","NA","NA",0,0,0,"NA","NA",1,0,sep="\t",file=f)
            for fn, reads in [("S1",[("i:1:a:1:1000:1:1",plant),("i:1:a:1:1000:2:1",animal),
                                    ("i:1:b:1:1000:1:1",plant)]),("S2",[("SRR.3",plant)])]:
                with gzip.open(up/"Cleandata"/(fn+".clean.fq.gz"),"wt") as f:
                    for name,seq in reads:
                        print("@"+name,seq,"+","I"*len(seq),sep="\n",file=f)
            with chdir(root/"03d"), patch.object(count_sources,"ROOT",root), patch.object(count_sources,"DB",db):
                args = SimpleNamespace(focus=None, extra=None, cores=None)
                count_sources.run(args)
                compare.main()
                records = list(table("comparison/rates.tsv"))
                self.assertEqual([r["source"] for r in records], ["i:1:a:1","i:1:b:1","UNKNOWN"])
                self.assertEqual([r["animal"] for r in records],["1","0","0"])
                self.assertEqual([r["strict"] for r in records],["NA"]*3)
                self.assertEqual(sum(int(r["clean"]) for r in records),4)
                with self.assertRaises(FileExistsError):
                    count_sources.run(args)
                with self.assertRaises(FileExistsError):
                    compare.main()
