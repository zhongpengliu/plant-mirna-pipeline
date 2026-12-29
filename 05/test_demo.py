"""两库合成示例。所有输出写入独立临时目录，不读取或改动本批结果。"""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from records import table, write


class Demo(unittest.TestCase):
    def test_wrong_reference(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            work, inputs, ref = root/"05", root/"04/inputs", root/"03a/01_genome"
            for folder in (work, inputs, ref):
                folder.mkdir(parents=True)
            (ref/"genome.fa").write_text(">ChrA\nAAAA\n")
            (inputs/"genome.fa").write_text(">ChrA\nAAAT\n")
            cmd = [sys.executable, "-B", str(Path(__file__).resolve().with_name("sources.py"))]
            result = subprocess.run(cmd, cwd=work, capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("与 03a 不一致", result.stderr)
            self.assertFalse((work/"05a").exists())

    def test_new_species(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            work, old, ref = root/"05",root/"04",root/"03a/01_genome"
            for path in (work,ref,old/"inputs",old/"predictions/all",old/"comparison",old/"evidence",
                         old/"srnaminer/all/run/miRNA_identification",old/"mirador/all/run"):
                path.mkdir(parents=True)
            a,b = "AGCTACGGTACAGTGATGCCC","GGTCAATAGTATAGGTCGAGC"
            pre = a+"TCTAGC" + b
            genome = "A"*20+pre+"C"*20
            (ref/"genome.fa").write_text(">ctgZ\n"+genome+"\n")
            (ref/"genome.fa.fai").write_text("ctgZ\t88\t6\t88\t89\n")
            (ref/"summary.tsv").write_text("metric\tvalue\nte_intervals\tNA\n")
            (old/"inputs/genome.fa").symlink_to(ref/"genome.fa")
            (old/"inputs/genome.fa.fai").write_bytes((ref/"genome.fa.fai").read_bytes())
            (old/"srnaminer/all/run/miRNA_identification/miRNA.gff3").write_text("##gff-version 3\n")
            (old/"mirador/all/run/precursors.fa").write_text(">ir_A\n"+genome[13:75]+"\n")
            coords = ["ctgZ","+",21,41,a,48,68,b]
            hits = [["miRador","","ir_A","ctgZ","+",48,68,b,21,41,a]]
            for sample in ("leafA","rootB"):
                stem = sample+"_trimmed"
                dest = old/"mirdp2"/sample/stem
                dest.mkdir(parents=True)
                (dest/(stem+"_filter_P_prediction")).write_text(
                    f"ctgZ\t+\tr1\tp1\t22..42\t22..69\t{a}\t{pre}\n")
                hits.append(["miRDeep-P2",sample,"p1/r1",*coords])
            write(old/"predictions/all/calls.tsv","tool library id chrom strand first_start first_end "
                  "first_seq second_start second_end second_seq",hits)
            write(old/"predictions/all/libraries.tsv","sample clean",[["leafA",5],["rootB",3]])
            write(old/"comparison/duplex.tsv","chrom strand left_start left_end left_seq "
                  "right_start right_end right_seq all",[[*coords,"miRador,miRDeep-P2"]])
            write(old/"evidence/sequence_reads.tsv","sequence clean_total detected_libraries mature_id "
                  "star_id genome_loci nc_types rootB leafA",[[a,5,2,"","",1,"",1,4],[b,1,1,"","",1,"",0,1]])
            for script in ("sources.py","integrate.py","windows.py"):
                cmd = [sys.executable,"-B",str(Path(__file__).resolve().with_name(script))]
                subprocess.run(cmd, cwd=work, check=True, capture_output=True)
                repeated = subprocess.run(cmd, cwd=work, capture_output=True)
                self.assertNotEqual(repeated.returncode,0)
                self.assertIn(b"FileExistsError",repeated.stderr)
            row, = table(work/"05b/duplex.tsv")
            self.assertEqual((row["co_samples"],row["5p_TE_nt"]), ("leafA","NA"))
            export, = table(work/"05c/id_map.tsv")
            self.assertEqual(export["precursor_count"],"2")
            self.assertEqual(len(export["source_ids"].split(",")),3)
            self.assertEqual((work/"05c/hairpin.fa").read_text().splitlines()[1],genome[10:78])
