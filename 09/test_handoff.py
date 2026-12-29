"""模拟 03a 参考表、08 比较及 09c 配对表。仅在临时目录写入。"""
import unittest
from contextlib import chdir
from pathlib import Path
from tempfile import TemporaryDirectory

from annotate import by_contrast, check_pairs, check_sensitivity, expression
from prepare import reference
from tables import save


class Handoff(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.enterContext(chdir(tmp.name))
        for folder in ("08/08a","08/08c","09"):
            Path(folder).mkdir(parents=True)
        self.enterContext(chdir("09"))

    def test_reference(self):
        path = Path("main_reference.tsv")
        header = "resource\tversion\tpath_from_03a\n"
        genome = "genome\tbuild\t01_genome/genome.fa\n"
        fai = "fasta_index\tbuild\t01_genome/genome.fa.fai\n"
        genes = "genes\tref2\t02_compare/ref2/genes.gff3\n"
        path.write_text(header+genes+genome+fai)
        self.assertEqual(reference(Path("."))[0], "ref2")
        for wrong in (genes.replace("ref2/", "other/")+fai,
                      genes+genome+fai.replace("build","old"), genes+genes+fai):
            path.write_text(header+wrong)
            with self.assertRaises(ValueError):
                reference(Path("."))

    def project(self, partial=False):
        self.guides = dict(q=dict(grade="S1",scope="TEST",sequence="ACGT"*5),
                           r=dict(grade="S2",scope="LOW",sequence="TGCA"*5))
        pairs = [dict(numerator=a,denominator=b,comparison=f"{a}_vs_{b}")
                 for a,b in [("01","1"),("1","01")]]
        save("../08/08a/contrasts.tsv","numerator denominator comparison",pairs)
        self.main = [dict(p,sequence_id="q",grade="S1",sequence="ACGT"*5,n_bh="1",status="OK",
                          call=call,log2FC=lfc,shrunk_log2FC=lfc,padj="0.01",SE="0.5")
                     for p,call,lfc in zip(pairs,("UP","DOWN"),("2","-2"))]
        save("../08/08c/all.tsv"," ".join(self.main[0]),self.main[:1] if partial else self.main[::-1])

    def test_missing_whole_contrast(self):
        self.project(partial=True)
        with self.assertRaises(ValueError):
            list(expression(self.guides))

    def test_missing_result_is_not_low(self):
        self.project()
        row = dict(self.main[0],call="UNTESTED",status="COOK",padj="NA")
        self.assertEqual(len(by_contrast([row])),1)
        del row["call"]
        with self.assertRaises(ValueError):
            by_contrast([row])

    def test_optional_checks(self):
        self.project()
        self.assertEqual([r["call"] for r in expression(self.guides)],["UP","LOW","DOWN","LOW"])
        depth = Path("../08/08d/all.tsv")
        depth.parent.mkdir()
        with self.assertRaises(FileNotFoundError):
            list(expression(self.guides))
        data = [dict(m,scenario="clean_depth",main_call=m["call"],main_status="OK",main_SE="0.5",
                     main_log2FC=m["log2FC"],main_shrunk=m["shrunk_log2FC"],main_padj=m["padj"])
                for m in self.main]
        save(depth," ".join(data[0]),data)
        self.assertEqual(next(expression(self.guides))["depth_check"],"KEPT")
        path = Path("../08/normalization/stability.tsv")
        path.parent.mkdir()
        stable = [dict(m,clean_n="1",all_S1_scales="1",all_scales="1") for m in self.main]
        save(path," ".join(stable[0]),stable)
        self.assertEqual(next(expression(self.guides))["all_scales"],"1")
        for d,s in [(dict(denominator="01"),{}), (dict(n_bh="2"),{}), ({},dict(padj="0.02")),
                    ({},dict(clean_n="0")), ({},dict(all_S1_scales="0"))]:
            with self.subTest(d=d,s=s), self.assertRaises(ValueError):
                check_sensitivity(("q","01_vs_1"),self.main[0],dict(data[0],**d),dict(stable[0],**s))

    def test_empty_or_missing_hits(self):
        self.project()
        counts = {q:dict(g,T1="0",T2="0",T3="0") for q,g in self.guides.items()}
        check_pairs(self.guides, counts, {})
        counts["q"]["T1"] = "2"
        with self.assertRaises(ValueError):
            check_pairs(self.guides, counts, {})
        hit = dict(gene_id="g",tier="T1")
        with self.assertRaises(ValueError):
            check_pairs(self.guides, counts, {("q",):[hit,hit]})
