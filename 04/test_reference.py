"""合成参考测试。只在临时目录构造两个虚拟物种，不需要外部实验数据。"""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from reference import build
from reference_scope import Scope, SOURCES, choose_scope, taxon_for
from reference_models import load_species, partner, project

A = "ACGCTTACGTACGAACTTCA"
B = "TGAAGACAGTTGTAAACGTTA"
HP = A+"GCATAGCTAGCAT"+B
TAXON = "Species x"


VERSIONS = {"miRBase":"test-m","PmiREN":"test-p"}


def scope(taxon=TAXON, subspecies=(), sources=SOURCES):
    return Scope(taxon, subspecies, sources, VERSIONS)


def fixture(folder):
    (folder/"mature.fa").write_text(f">M1\n{A}\n>M2\n{B}\n")
    (folder/"star.fa").write_text(f">S7\n{B}\n")
    (folder/"hairpin.fa").write_text(f">H3\n{HP}\n")
    path = folder/"annotation.tsv"
    path.write_text("sequence_id\tsource\ttaxon\taccession\tlabel\tfamily\trole\tprecursor_accessions\trelationship\n"
        f"M2\tmiRBase\t{TAXON}\tx2\tx-3p\t\tmature\tXX\tname_and_sequence\n"
        f"H3\tPmiREN\t{TAXON}\tY\ty\t\thairpin\tY\tsource_ID\n"
        f"S7\tPmiREN\t{TAXON}\tY\ty*\t\tstar\tY\tsource_ID\n"
        f"H3\tmiRBase\t{TAXON}\tXX\tx\t\thairpin\tXX\tself\n"
        f"M1\tPmiREN\t{TAXON}\tY\ty\t\tmature\tY\tsource_ID\n"
        f"M1\tmiRBase\t{TAXON}\tx1\tx-5p\t\tmature\tXX\tname_and_sequence\n"
        "M1\tmiRBase\tSpecies y\tx1\tz\t\tmature\t\tunresolved\n")
    return path


class Reference(unittest.TestCase):
    def test_membership_and_strands(self):
        with TemporaryDirectory() as tmp:
            folder=Path(tmp)
            path=fixture(folder)
            positions={"H3":{("scaf2","-",4,len(HP)+3),("scaf9","+",7,len(HP)+6)}}
            result=build((20,21),load_species(folder,scope()),positions)
            models,events,rows=result
            self.assertEqual(len(models),4)
            self.assertEqual(len(rows),2)
            self.assertEqual(len(events),6)
            self.assertEqual({r[3] for r in models},{"annotated_star","paired_mature"})
            self.assertEqual({r[0]:r[4] for r in rows},{A:"",B:"PmiREN"})
            self.assertTrue(all(r[8]==A and r[11]==B for r in models))
            self.assertEqual({(r[5],r[6],r[9]) for r in models},
                             {("+",7,7+len(HP)-len(B)),("-",4+len(HP)-len(A),4)})
            head,*data=path.read_text().splitlines()
            path.write_text("\n".join([head,*reversed(data)])+"\n")
            self.assertEqual(result,build((20,21),load_species(folder,scope()),positions))

    def test_zero_hits_and_other_taxon(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            fixture(root)
            self.assertEqual(build((18,30),load_species(root,scope("absent")),{}),([],[],[]))
            models,events,rows=build((20,20),load_species(root,scope()),{})
            self.assertFalse(models)
            self.assertEqual({r[5] for r in events},{"no_exact_precursor","outside_assay"})
            self.assertEqual([r[0] for r in rows],[A])
            _,events,_=build((18,30),load_species(root,scope("Species y")),{})
            self.assertEqual(events[0][5],"unresolved")

    def test_database_damage(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            path=fixture(root)
            original=path.read_text()
            for broken in [original.replace("x1\tx-5p\t\tmature\tXX","x1\tx-5p\t\tmature\tBAD"),
                           original.replace("M2\t","unknown\t"),original+original.splitlines()[1]+"\n"]:
                path.write_text(broken)
                with self.assertRaises(ValueError):
                    load_species(root,scope())
            (root/"star.fa").unlink()
            with self.assertRaises(FileNotFoundError):
                load_species(root,scope())

    def test_independent_taxon(self):
        with TemporaryDirectory() as tmp:
            path=Path(tmp)/"species.tsv"
            path.write_text("prefix\torganism\tclade\np\tPlant a\tViridiplantae\na\tOther a\tMetazoa\n")
            self.assertEqual(taxon_for(dict(species_code="p"),path),"Plant a")
            self.assertEqual(taxon_for(dict(species_code="custom",reference_taxon=TAXON),path),TAXON)
            for settings in [dict(species_code="p",reference_taxon=TAXON),dict(species_code="unknown"),
                             dict(species_code="a",reference_taxon=TAXON)]:
                with self.assertRaises(ValueError):
                    taxon_for(settings,path)

    def test_explicit_subspecies_and_source(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = fixture(root)
            sub = TAXON+" subsp. alpha"
            # 另一个学名故意重用亲本编号。不得串用同名亲本，或复制同序列的计数行。
            rows = [r.replace(TAXON, sub) for r in path.read_text().splitlines() if "PmiREN" in r]
            with path.open("a") as f:
                print(*rows, sep="\n", file=f)
            base = load_species(root,scope())
            self.assertEqual({r[0] for r in base.records if not r[-1]},{sub})
            self.assertEqual(len(base.parents),2)
            selected = scope(subspecies=(sub,),sources=("PmiREN",))
            data = load_species(root,selected)
            self.assertEqual(set(data.parents),{(n,"PmiREN","Y") for n in (sub,TAXON)})
            models,events,panel = build((20,21),data,{"H3":{("scaf","+",1,len(HP))}})
            self.assertEqual({m[-1] for m in models},{sub,TAXON})
            self.assertEqual(len(events),2)
            self.assertEqual(len(panel),2)
            self.assertTrue(all(r[1]==TAXON+","+sub for r in panel))
            self.assertEqual({r[1] for r in data.records if not r[-1]},{"miRBase"})
            for bad in (scope(subspecies=(sub+"a",)),scope(subspecies=(sub,),sources=("miRBase",))):
                with self.assertRaises(ValueError):
                    load_species(root,bad)
            path.write_text(path.read_text().replace(rows[0]+"\n",""))
            with self.assertRaises(ValueError):
                load_species(root,selected)

    def test_scope_settings(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"species.tsv"
            path.write_text(f"prefix\torganism\tclade\np\t{TAXON}\tViridiplantae\n")
            config = {s.lower():dict(version=v) for s,v in VERSIONS.items()}
            def choose(**kw):
                return choose_scope(dict(species_code="p",**kw),path,config)
            sub = TAXON+" subsp. alpha"
            self.assertEqual(choose().subspecies,())
            self.assertEqual(choose(reference_subspecies=[sub]).subspecies,(sub,))
            self.assertEqual(choose(reference_sources=["miRBase"]).sources,("miRBase",))
            for invalid in (["Species xx subsp. alpha"],["Other x subsp. alpha"],[sub,sub],
                            [" "],["alpha"],[TAXON],[1],sub,None):
                with self.assertRaises(ValueError):
                    choose(reference_subspecies=invalid)
            for invalid in ([],["PmiREN","PmiREN"],["another"],"PmiREN",[3]):
                with self.assertRaises(ValueError):
                    choose(reference_sources=invalid)
            with self.assertRaises(ValueError):
                choose(reference_subspecie=[sub])

    def test_inferred_is_not_observed(self):
        r=dict(source="miRBase",role="mature",label="p-test-5p",sequence=A)
        with patch("reference_models.fold",return_value="."*len(HP)),patch("reference_models.star_interval") as predict:
            predict.return_value=(len(HP)-len(B)+1,len(HP))
            self.assertEqual(partner(r,[r],HP,(18,30))[1],"inferred_partner")
            predict.return_value=None
            self.assertEqual(partner(r,[r],HP,(18,30)),(None,"unresolved_partner"))
        self.assertEqual(partner(r,[r],HP+A,(18,30)),(None,"repeated_guide"))
        with self.assertRaises(ValueError):
            project(5,15,"-",0,A)
