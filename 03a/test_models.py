"""用可手动核对的微型 GFF3 测试转录本、CDS 和分组。"""
from io import StringIO
import unittest
from models import read_models, splice, translate

# 正向基因组 AAATTTGGGCAT。负链外显子 9..12、1..5 拼成 ATGC AA TTT。
MINUS = """c\tx\tgene\t1\t12\t.\t-\t.\tID=g
c\tx\tmRNA\t1\t12\t.\t-\t.\tID=t;Parent=g
c\tx\texon\t1\t5\t.\t-\t.\tParent=t
c\tx\texon\t9\t12\t.\t-\t.\tParent=t
c\tx\tCDS\t1\t5\t.\t-\t2\tParent=t
c\tx\tCDS\t9\t12\t.\t-\t0\tParent=t
"""
DNA = {"c": b"AAATTTGGGCAT"}


class Models(unittest.TestCase):
    def test_minus_strand_translation_and_splice(self):
        model = read_models(StringIO(MINUS), {"c": 12})["t"]
        self.assertEqual(model.gene, "g")
        self.assertEqual(splice(model, DNA, model.exons), b"ATGCAATTT")
        cds = splice(model, DNA, model.cds)
        self.assertEqual(cds, b"ATGCAATTT")
        self.assertEqual(translate(cds), "MQF")
        self.assertEqual(translate(b"ATGTAATAG"), "M**")
        self.assertFalse(model.phase_error())

    def test_inconsistent_coordinates_and_relationships(self):
        for bad in [MINUS.replace("9\t12", "9\t15"),
                    MINUS.replace("Parent=g", "Parent=not_a_gene"),
                    MINUS.replace("Parent=t", "Parent=not_a_tx"),
                    MINUS.replace("CDS\t1\t5", "CDS\t1\t6"),
                    MINUS.replace("exon\t1\t5", "exon\t1\t10"),
                    MINUS.replace("exon\t1\t5\t.\t-", "exon\t1\t5\t.\t+"),
                    MINUS.replace("\t2\tParent", "\t.\tParent"),
                    MINUS + MINUS]:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                read_models(StringIO(bad), {"c": 12})

    def test_shared_exons_and_cds_phase(self):
        second = MINUS.splitlines()[1].replace("ID=t", "ID=u")
        shared = MINUS.replace("Parent=t", "Parent=t,u").replace("\t2\tParent", "\t1\tParent")
        models = read_models(StringIO(shared + second + "\n"), {"c": 12})
        self.assertEqual(models["u"].exons, [(9, 12), (1, 5)])
        self.assertTrue(models["t"].phase_error())

    def test_cds_only_not_labeled_complete(self):
        no_exon = "\n".join(line for line in MINUS.splitlines() if "\texon\t" not in line)
        self.assertEqual(read_models(StringIO(no_exon), {"c": 12})["t"].scope, "CDS_ONLY")
