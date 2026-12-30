"""模拟参考与预测重合、多重定位、两种分组顺序和不完整输入。"""
import contextlib
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from records import Genome, members, write
from reference import COUNTS, META, PAIR, MODELS, OUTCOMES, build
from reference_scope import SCOPE, RECORDS, reference_settings
from reference_models import load_species
from reference_join import add_reference
from sources import verify
from test_reference import A, B, HP, TAXON, fixture


def project(limits=(18,30),ambiguous=False):
    for path in ("01-02","03b/miRNA","04/reference","05"):
        Path(path).mkdir(parents=True)
    Path("01-02/library_profile.toml").write_text(f"min_length={limits[0]}\nmax_length={limits[1]}\n")
    Path("03b/database.toml").write_text('[mirbase]\nspecies="names.tsv"\nversion="m"\n[pmiren]\nversion="p"\n')
    Path("03b/names.tsv").write_text(f"prefix\torganism\tclade\nx\t{TAXON}\tViridiplantae\n")
    Path("04/resources.toml").write_text('species_code="x"\n')
    fixture(Path("03b/miRNA"))
    if ambiguous:
        for label in ("mature","hairpin"):
            path=Path(f"03b/miRNA/{label}.fa")
            path.write_text(path.read_text().replace(A,"N"+A[1:]))
    n=len(HP)
    Path("genome.fa").write_text(">a\n"+HP+"\n>b\n"+HP+"\n")
    Path("genome.fa.fai").write_text(f"a\t{n}\t3\t{n}\t{n+1}\nb\t{n}\t{n+7}\t{n}\t{n+1}\n")
    pos={"H3":{("a","+",1,n),("b","+",1,n)}}
    scope,_ = reference_settings(Path("."))
    data = load_species(Path("03b/miRNA"),scope)
    models,outcomes,meta=build(limits,data,{} if ambiguous else pos)
    out = Path("04/reference")
    write(out/"scope.tsv",SCOPE,data.scope_rows)
    write(out/"scope_records.tsv",RECORDS,data.records)
    write(out/"models.tsv",MODELS,models)
    write(out/"outcomes.tsv",OUTCOMES,outcomes)
    write(out/"panel.tsv",META+" "+COUNTS+" S7 T_2 B",
          [[*row,8,2,"M1","",2,0,"",1,7,0] for row in meta])


class Join(unittest.TestCase):
    def test_early_exit_with_parent(self):
        # 读取真实 04 构建函数的输出。已登记亲本仍可能在 04 的范围检查前退出。
        for limits,bad in [((21,25),False),((18,20),False),((23,25),False),((18,30),True)]:
            with self.subTest(limits=limits,bad=bad),TemporaryDirectory() as tmp,contextlib.chdir(tmp):
                project(limits,bad)
                path=Path("04/reference/outcomes.tsv")
                text=path.read_text()
                reason="ambiguous_sequence" if bad else "outside_assay"
                self.assertIn("\t\t"+reason+"\t\t"+TAXON+"\n",text)
                def merge():
                    genome=Genome("genome.fa")
                    with contextlib.closing(genome.file),contextlib.chdir("05"):
                        add_reference(defaultdict(list),genome,verify,["S7","T_2","B"])
                merge()
                line=next(line for line in text.splitlines() if "\t"+reason+"\t" in line)
                for replacement in ("",line+"\n"+line,line.replace(reason,"no_exact_precursor"),
                                    line.replace("\t\t"+reason,"\tX\t"+reason),line.replace("\t\t"+TAXON,"\tfake\t"+TAXON)):
                    path.write_text(text.replace(line+"\n",replacement+"\n" if replacement else "",1))
                    with self.assertRaises(ValueError):
                        merge()

    def test_checks(self):
        for how in ("ok","missing","broken","other_taxon","wrong_totals","absent_model","wrong_parent","missing_scope","changed_scope","changed_sources","bad_taxon","wrong_label"):
            with self.subTest(how=how),TemporaryDirectory() as tmp,contextlib.chdir(tmp):
                project()
                panel = Path("04/reference/panel.tsv")
                if how=="missing":
                    panel.rename(panel.with_name("other"))
                if how=="broken":
                    panel.write_text("sequence\tS7\n")
                if how=="other_taxon":
                    panel.write_text(panel.read_text().replace(TAXON,"Other"))
                if how=="missing_scope":
                    Path("04/reference/scope.tsv").unlink()
                if how=="changed_scope":
                    p=Path("04/reference/scope_records.tsv")
                    p.write_text(p.read_text().replace("\t1\n","\t0\n"))
                if how=="changed_sources":
                    Path("04/resources.toml").write_text('species_code="x"\nreference_sources=["miRBase"]\n')
                if how=="bad_taxon":
                    p=Path("04/reference/models.tsv")
                    p.write_text(p.read_text().replace(TAXON,TAXON+" subsp. alpha"))
                if how=="wrong_label":
                    p=Path("04/reference/outcomes.tsv")
                    p.write_text(p.read_text().replace("x-5p","x-3p"))
                if how=="wrong_totals":
                    panel.write_text(panel.read_text().replace("\t1\t7\t0\n","\t1\t8\t0\n"))
                if how=="absent_model":
                    p=Path("04/reference/outcomes.tsv")
                    p.write_text(p.read_text().splitlines()[0]+"\n")
                if how=="wrong_parent":
                    p=Path("04/reference/models.tsv")
                    p.write_text(p.read_text().replace(HP,A+A))
                genome=Genome("genome.fa")
                groups=defaultdict(list)
                with contextlib.closing(genome.file),contextlib.chdir("05"):
                    def merge():
                        add_reference(groups,genome,verify,["S7","T_2","B"])
                    if how=="ok":
                        merge()
                        self.assertEqual(len(groups),2)
                        self.assertEqual(sum(map(len,groups.values())),4)
                        self.assertTrue(all(not row[0] for group in groups.values() for row in group))
                    else:
                        with self.assertRaises((ValueError,FileNotFoundError)):
                            merge()

    def test_reference_cannot_cast_vote(self):
        with TemporaryDirectory() as tmp:
            p=Path(tmp)/"sources.tsv"
            row=["s","d","a","+",1,20,A,34,54,B,"miRador","","X","","reference"]
            write(p,"source_id duplex_id "+PAIR+" tool library original_id primary_arm source_type",[row])
            with self.assertRaises(ValueError):
                members(p)
