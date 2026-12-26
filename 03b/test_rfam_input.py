"""用合成家族验证原始 Rfam 文件与 03b 家族标签的衔接。"""
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import unittest

from common import fasta
from rfam import build
from rfam_input import family_table, merge, selection


class RfamSourceTest(unittest.TestCase):
    def test_shared_families(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            with gzip.open(root/"family.txt.gz","wt") as meta:
                for i, kind in enumerate(["rRNA","tRNA","miRNA","snRNA"],1):
                    cols = ["RF%05d"%i,kind]+[""]*17
                    cols[15] = "2" if i<4 else "0"
                    cols[18] = f"Gene; {kind};"
                    meta.write("\t".join(cols)+"\n")
            chosen = selection(root/"family.txt.gz")
            self.assertEqual(list(chosen),["RF00001","RF00002"])
            for acc in chosen:
                with gzip.open(root/(acc+".fa.gz"),"wt") as f:
                    f.write(">a\nacguRY\n>b\nACGTNN\n")
            out = root/"input.fa.gz"
            table = root/"families.tsv"
            table.write_text(family_table(chosen))
            merge(chosen,root,out)
            self.assertEqual(list(fasta(out)),[("RF00001;rRNA,RF00002;tRNA","ACGTNN")])
            build({"families":table,"fasta":out},root/"output")
            with self.assertRaises(FileExistsError):
                merge(chosen,root,out)
