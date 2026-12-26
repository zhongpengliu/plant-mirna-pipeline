"""测试不同染色体名、重复库格式、负链、区间并集和缺失输入。"""
import contextlib
import io
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import catalog
import repeats
from repeat_intervals import attributes, category, classify, intersect, library
from tables import indexed, table, write
from test_quantification import mini_project


class Repeats(unittest.TestCase):
    def test_formats(self):
        self.assertEqual(attributes('Target "Motif:rnd-2_family-8" 1 22'), ("rnd-2_family-8",""))
        self.assertEqual(attributes("ID=i;Target=ID9 31 72 +"), ("ID9",""))
        self.assertEqual(attributes("Name=e%3A1;Classification=LTR%2FCopia"), ("e:1","LTR/Copia"))
        self.assertEqual(attributes("ID=not_a_family;Name=X#DNA/hAT"), ("X","DNA/hAT"))
        self.assertEqual(attributes("ID=some_region"), ("",""))
        self.assertEqual(classify("X","",{"X":"unknown"})[1],"unknown")
        self.assertEqual(classify("Y","",{"X":"unknown"})[1],"unresolved")
        self.assertEqual(classify("","TIR/DTA",{})[1],"te")
        self.assertEqual([category(n) for n in ("LTR/unknown","unknown","Simple_repeat","rRNA","Satellite","new")],
                         ["te","unknown","simple","other","other","unresolved"])
        with self.assertRaises(ValueError):
            classify("a","LINE/L1",{"a":"unknown"})

    def test_library_quality(self):
        with TemporaryDirectory() as tmp:
            p=Path(tmp)/"repeats.fa"
            p.write_text(">fam#LTR/Gypsy long description\nTG\nCC\n>id\nAT\n")
            self.assertEqual(library(p),{"fam":"LTR/Gypsy","id":""})
            for data in ("",">a\n",">a\n>b\nAC\n",">z\nAC\n>z\nTG\n","AC\n"):
                p.write_text(data)
                with self.assertRaises(ValueError):
                    library(p)

    def test_boundaries_and_union(self):
        with TemporaryDirectory() as tmp:
            p=Path(tmp)/"r.gff"
            p.write_text("##gff-version 3\n"+"".join(
                f"leafA\tx\trepeat\t{x}\t{y}\t.\t-\t.\tName={n}\n"
                for x,y,n in [(1,9,"a"),(9,10,"a"),(10,15,"b"),(10,15,"b"),(15,19,"c"),(20,21,"b")]))
            a=[dict(start=10,end=19,duplex_id="v",arm="3p",chrom="leafA")]
            h,n=intersect(p,{"leafA":21},a,{"a":"unknown","b":"DNA/Mutator","c":"Satellite"})
            hits=h["v","3p"]
            self.assertEqual((len(hits),sum(n.values())),(4,6))
            e=repeats.evidence(hits,True)
            self.assertEqual((e["repeat_nt"],e["te_nt"],e["groups"]),(10,6,"other,te,unknown"))
            self.assertEqual(repeats.evidence(intersect(p,{"leafA":21},a,{})[0]["v","3p"],True)["status"],
                             "unresolved_only")
            with self.assertRaisesRegex(ValueError,"共同"):
                intersect(p,{"leafA":21},a,{"abc":"DNA"})
            with self.assertRaises(ValueError):
                intersect(p,{"leafA":20},a,{})

    def test_generic_project(self):
        for mode in ("absent","interval","direct","paired","wrong_coverage","wrong_genome"):
            with self.subTest(mode=mode), TemporaryDirectory() as tmp, contextlib.chdir(tmp):
                out=Path("07")
                out.mkdir()
                with contextlib.chdir(out), contextlib.redirect_stdout(io.StringIO()):
                    demo_reference(mode)
                    catalog.main()
                    if mode.startswith("wrong"):
                        with self.assertRaisesRegex(ValueError,"覆盖不符|参考序列不符"):
                            repeats.main()
                        continue
                    repeats.main()
                    pairs=indexed("07d/duplex.tsv","duplex_id")
                    self.assertEqual(len(table("07d/arms.tsv")),6)
                    self.assertEqual(pairs["ff"]["status"],"not_assessed" if mode=="absent" else "no_overlap")
                    self.assertEqual(pairs["dd"]["5p_repeat_nt"],"NA" if mode=="absent" else "11")
                    self.assertEqual(pairs["hh"]["status"],dict(absent="not_assessed",interval="unresolved_only",
                                     paired="te_overlap",direct="te_overlap")[mode])
                    with self.assertRaises(FileExistsError):
                        repeats.main()


def demo_reference(mode):
    mini_project()
    root=Path("../03a/01_genome")
    root.mkdir(parents=True)
    pairs=table("../06/06c/duplex.tsv")
    seq=list("N"*250)
    for p in pairs:
        p.update(guide_homology="no_match")
        for side in ("5p","3p"):
            left,right=int(p[side+"_start"]),int(p[side+"_end"])
            seq[left-1:right]=p[side+"_seq"].translate(str.maketrans("ACGT","TGCA"))[::-1]
            p[side+"_TE_nt"]="NA" if mode=="absent" else str(max(0,min(right,120)-max(left,110)+1))
        if mode!="absent":
            p["te"]="overlap" if p["duplex_id"]!="ff" else "none"
    if mode=="wrong_genome":
        seq[109]="N"
    if mode=="wrong_coverage":
        pairs[0]["5p_TE_nt"]="7"
    # 替换的只是临时测试夹具。原始项目目录不参与。
    Path("../06/06c/duplex.tsv").rename("../06/06c/input.tsv")
    for path in ("../06/06c/duplex.tsv","../05/05b/duplex.tsv"):
        write(path,pairs)
    (root/"genome.fa").write_text(">scaffold-11\n"+"".join(seq)+"\n")
    (root/"genome.fa.fai").write_text("scaffold-11\t250\t13\t250\t251\n")
    config='genome="01_genome/genome.fa"\n'
    if mode!="absent":
        config+='te="01_genome/TE.gff"\n'
        attr="Name=aa;Classification=DNA/hAT" if mode=="direct" else 'Target "Motif:aa" 1 11'
        (root/"TE.gff").write_text("scaffold-11\tRM\tsimilarity\t110\t120\t.\t+\t.\t"+attr+"\n")
    if mode=="paired":
        config+='repeat_families="01_genome/repeat_families.fa"\n'
        (root/"repeat_families.fa").write_text(">aa#LTR/Copia\nATGC\n")
    (root.parent/"reference.toml").write_text(config)
