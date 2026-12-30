"""在临时目录验证跨项目计数约定。只使用人工构造的序列和表头。"""
import contextlib
import io
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import audit
import catalog
import quantify
from tables import indexed, new_folder, write


class Rules(unittest.TestCase):
    def test_locus_separate_from_structure(self):
        d = dict(result="Fail",exact_n="2",placed_n="2",anchored_n="2",long_review="0")
        self.assertEqual(catalog.locus_grade(d),"L1")
        self.assertEqual(catalog.arm_grade(d,"5p"),"S3")
        d["anchored_n"] = "0"
        self.assertEqual(catalog.locus_grade(d),"L2")
        d["exact_n"] = d["placed_n"] = "1"
        self.assertEqual(catalog.locus_grade(d),"L3")
        self.assertEqual(catalog.locus_grade(dict(d,result="NOT_SCORED")),"NA")
        self.assertEqual(catalog.locus_grade(dict(d,anchored_n="NA")),"NA")

    def test_long_requires_four(self):
        for n,grade in (("3","L3"),("4","L1")):
            d = dict(result="Pass",tier="Tier2",reasons="long_product_requires_independent_evidence",
                     exact_n=n,placed_n=n,anchored_n=n,long_review="1",dominant="3p")
            self.assertEqual(catalog.locus_grade(d),grade)
            self.assertEqual(catalog.arm_grade(d,"3p"),"S2")

    def test_same_pair_for_evidence(self):
        d = {"duplex_id":"D","preferred":"D","result":"Pass","tier":"Tier2","exact_n":"2",
             "stable":"1","dominant":"5p","5p_id":"id","guide_id":"id","5p_seq":"A"*20}
        for reason in catalog.LOCATION:
            d["reasons"] = reason
            self.assertEqual(catalog.arm_grade(d,"5p"),"S1")
            self.assertEqual(catalog.arm_grade(d,"3p"),"S2")
            d["reasons"] += ",boundary_not_resolved"
            self.assertEqual(catalog.arm_grade(d,"5p"),"S2")
        d["reasons"] = "other_ncRNA"
        self.assertEqual(catalog.arm_grade(d,"5p"),"S2")

    def test_tied_arms(self):
        d = dict(tier="Tier2",result="Pass",dominant="",reasons="arm_uncertain")
        self.assertEqual([catalog.arm_grade(d,s) for s in ("5p","3p")],["S2","S2"])

    def test_malformed_counts(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"data"
            for line in ("2\tAC\t1\n","2\tCC\t-1\n","2\tGC\t0\n","3\tGC\t2\n","2\tGC\t3\t4\n"):
                path.write_text("id\tsequence\tleaf\n1\tAC\t1\n"+line)
                with self.assertRaises(ValueError):
                    quantify.select_counts(path,{"leaf":{"clean":"2","distinct":"2"}},{"AC"})

    def test_existing_result_stops(self):
        with TemporaryDirectory() as tmp:
            out = new_folder(Path(tmp)/"old")
            (out/"data").write_text("keep")
            with self.assertRaises(FileExistsError):
                new_folder(out)
            self.assertEqual((out/"data").read_text(),"keep")


def mini_project():
    # 两个生物样本，03c 与 06 表头相反。两个负链位置共用同一臂，并另有 5′ 边界。
    a = "ACGT"*5+"G"
    b = a[1:]
    c = "TGCA"*5
    samples = ["root_A","shoot-X"]
    for name in ("01-02","03c/counts","05/05b","06/06a/inputs","06/06b","06/06c"):
        Path("..",name).mkdir(parents=True)
    info = [dict(sample=s,group="leaf",clean="20") for s in samples]
    write("../01-02/release.tsv",[dict(r,status="PASS") for r in info]+
          [dict(sample="skip",group="leaf",clean="0",status="FAIL")])
    write("../06/06a/inputs/libraries.tsv",info)
    write("../03c/counts/samples.tsv",[dict(r,distinct=4) for r in info])
    values = {a:[7,5],b:[3,4],c:[2,1],a+"T":[8,10]}
    write("../03c/counts/counts.tsv", [dict(id=i,sequence=seq,**{samples[1]:values[seq][1],samples[0]:values[seq][0]})
         for i,seq in enumerate(sorted(values),1)])
    refs = {"rA":a,"rB":b,"rC":c}
    seqs, pairs, libs, windows = [],[],[],[]
    for key,locus,guide in [("dd","z","rA"),("ff","y","rA"),("hh","z","rB")]:
        valid = guide=="rA"
        start = 30 if locus=="z" else 130
        d = dict(duplex_id=key,locus_id=locus,chrom="scaffold-11",strand="-",tier="Tier2",
             duplex_tools="miRador",duplex_tool_count=1,
             reasons="local_support_limited" if valid else "boundary_not_resolved",
             result="Pass",flags="",representative=key,preferred="dd" if locus=="z" else "ff",
             boundary="single" if locus=="y" else "one_replicated",dominant="5p",strict_n=2,exact_n=2 if valid else 1,
             conflict_id="",guide_difference="",candidate_count=1 if locus=="y" else 2,
             pass_count=1 if locus=="y" else 2,replicated_count=1,unscored_count=0,
             candidate_ids="ff" if locus=="y" else "dd,hh",replicated_ids="ff" if locus=="y" else "dd",
             placed_n=0,anchored_n=0,anchored_samples="",median_p0=80,median_p1=90,te="not_assessed",
             te24=0,long_review=0,submitted=1,stable=int(valid),guide_id=guide,wins_5p=2 if valid else 1,wins_3p=0)
        for arm,sid,pos in (("5p",guide,start+80),("3p","rC",start)):
            d.update({arm+"_id":sid,arm+"_seq":refs[sid],arm+"_reads":sum(values[refs[sid]]),
                      arm+"_start":pos,arm+"_end":pos+len(refs[sid])-1})
        pairs.append(d)
        windows.append(dict(mirscore_id=key,duplex_id=key,locus_id=locus,**{"5p_id":guide,"3p_id":"rC"}))
        for j,s in enumerate(samples):
            libs.append(dict(mirscore_id=key,duplex_id=key,sample=s,group="leaf",
                             exact_5p=values[refs[guide]][j],exact_3p=values[c][j]))
    for sid,seq in refs.items():
        hits = [d for d in pairs if sid in (d["5p_id"],d["3p_id"])]
        loci = sorted({d["locus_id"] for d in hits})
        seqs.append(dict(sequence_id=sid,sequence=seq,length=len(seq),clean_total=sum(values[seq]),
            detected_libraries=2,genome_loci=2,precursor_count=len(hits),arm_site_count=len(loci),
            locus_count=len(loci),loci=",".join(loci),duplexes=",".join(d["duplex_id"] for d in hits),
            nc_types="",**dict(zip(samples,values[seq]))))
    write("../05/05b/sequences.tsv",seqs)
    write("../06/06c/duplex.tsv",pairs)
    write("../06/06c/homology.tsv",[dict(sequence_id=k,sequence=s,homology="no_match",families="",mature_ids="")
                                   for k,s in refs.items()])
    write("../06/06b/windows.tsv",windows)
    write("../06/06b/libraries.tsv",libs)


class SmallProject(unittest.TestCase):
    def test_conflict_handoff(self):
        with TemporaryDirectory() as tmp, contextlib.chdir(tmp):
            Path("07").mkdir()
            with contextlib.chdir("07"):
                mini_project()
                pairs = indexed("../06/06c/duplex.tsv", "duplex_id")
                d = pairs["dd"]
                catalog.check_boundary(d, pairs)
                for field, bad in (("preferred","hh"), ("replicated_count","2"), ("pass_count","0"),
                                   ("candidate_ids","hh,hh"), ("candidate_ids","dd,missing")):
                    with self.subTest(field=field), self.assertRaises(ValueError):
                        catalog.check_boundary(dict(d, **{field:bad}), pairs)
                for changed in (dict(candidate_ids="hh"),dict(locus_id="other"),dict(conflict_id="new")):
                    with self.assertRaises(ValueError):
                        catalog.check_boundary(d,dict(pairs,hh=dict(pairs["hh"],**changed)))
                pairs["hh"]["exact_n"] = "2"
                with self.assertRaises(ValueError):
                    catalog.check_boundary(d, pairs)

    def test_optional_order(self):
        pair = {"d": dict(duplex_id="d", result="Pass")}
        with TemporaryDirectory() as tmp, contextlib.chdir(tmp):
            Path("07").mkdir()
            with contextlib.chdir("07"):
                self.assertEqual(catalog.order_check(pair), {})
                path = Path("../06/order_check/duplex.tsv")
                path.parent.mkdir(parents=True)
                with self.assertRaises(FileNotFoundError):
                    catalog.order_check(pair)
                write(path, [dict(pair["d"], order_sensitive="0")])
                self.assertEqual(catalog.order_check(pair)["d"]["order_sensitive"], "0")
                with self.assertRaises(ValueError):
                    catalog.order_check({"d": dict(pair["d"], result="Fail")})

    def test_ends_copies_and_library_order(self):
        with TemporaryDirectory() as tmp, contextlib.chdir(tmp), contextlib.redirect_stdout(io.StringIO()):
            Path("07").mkdir()
            with contextlib.chdir("07"):
                mini_project()
                catalog.main()
                quantify.main()
                audit.main()
                x = indexed("07b/counts.tsv","sequence_id")
                self.assertEqual(len(x),3)
                self.assertEqual([r["root_A"] for r in x.values()],["7","3","2"])
                self.assertEqual([r["shoot-X"] for r in x.values()],["5","4","1"])
                f = indexed("07a/mirna_sequences.tsv","sequence_id")
                self.assertEqual([r["sequence_grade"] for r in f.values()],["S1","S2","S2"])
                self.assertEqual(f["rA"]["locus_grades"],"L2")
                self.assertEqual(indexed("07b/rpm.tsv","sequence_id")["rA"]["root_A"],"350000.00000000")
                self.assertEqual(indexed("07c/summary.tsv","sample")["root_A"]["other_clean"],"8")
                self.assertTrue((Path("07c")/"report.html").is_file())
                for step in (catalog.main,quantify.main,audit.main):
                    with self.assertRaises(FileExistsError):
                        step()
                x["rA"]["root_A"]="14"
                with self.assertRaises(ValueError):
                    audit.check_cells(quantify.libraries()[0],f,x,indexed("07b/rpm.tsv","sequence_id"),
                                      indexed("../05/05b/sequences.tsv","sequence_id"))

    def test_untested_is_not_zero(self):
        with TemporaryDirectory() as tmp, contextlib.chdir(tmp), contextlib.redirect_stdout(io.StringIO()):
            Path("07").mkdir()
            with contextlib.chdir("07"):
                mini_project()
                catalog.main()
                quantify.main()
                path = Path("07a/mirna_loci.tsv")
                path.write_text(path.read_text().replace("\tNA\tdd\t","\t0\tdd\t",1))
                with self.assertRaisesRegex(ValueError,"可选顺序对照"):
                    audit.main()
                self.assertFalse(Path("07c/report.html").exists())

    def test_altered_edge_table_blocks_report(self):
        with TemporaryDirectory() as tmp, contextlib.chdir(tmp), contextlib.redirect_stdout(io.StringIO()):
            Path("07").mkdir()
            with contextlib.chdir("07"):
                mini_project()
                catalog.main()
                quantify.main()
                path = Path("07a/mirna_loci.tsv")
                path.write_text(path.read_text().replace("dd,hh","dd"))
                with self.assertRaises(ValueError):
                    audit.main()
                self.assertFalse(Path("07c/report.html").exists())

    def test_zero_coverage_kept_as_zero(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"data"
            path.write_text("id\tsequence\tbud\n1\tTTTT\t5\n")
            selected = quantify.select_counts(path,{"bud":{"clean":"5","distinct":"1"}},{"TTT"})
            self.assertEqual(selected,{})

    def test_unobserved_arm_and_opposite_orientation(self):
        with TemporaryDirectory() as tmp, contextlib.chdir(tmp), contextlib.redirect_stdout(io.StringIO()):
            Path("07").mkdir()
            with contextlib.chdir("07"):
                mini_project()
                catalog.main()
                features = indexed("07a/mirna_sequences.tsv","sequence_id")
                seq = features["rA"]["sequence"]
                rc = seq.translate(str.maketrans("ACGT","TGCA"))[::-1]
                self.assertNotIn(rc,{r["sequence"] for r in features.values()})
                # 创建模拟输入的额外未检出臂，反向互补不能借用正向的丰度。
                with open("07a/mirna_sequences.tsv","a") as f:
                    row = dict(features["rA"],sequence_id="rc",sequence=rc,
                               sequence_grade="S3",detection="NOT_DETECTED",clean_total="0",detected_libraries="0")
                    print(*row.values(),sep="\t",file=f)
                extended = indexed("07a/sequence_evidence.tsv","sequence_id")
                with open("07a/sequence_evidence.tsv","a") as f:
                    row = dict(extended["rA"],sequence_id="rc",sequence=rc,sequence_grade="S3",
                               detection="NOT_DETECTED",clean_total="0",detected_libraries="0",
                               validation_status="Fail",all_results="Fail")
                    print(*row.values(),sep="\t",file=f)
                quantify.main()
                counts = indexed("07b/counts.tsv","sequence_id")
                self.assertEqual((counts["rc"]["root_A"],counts["rc"]["shoot-X"]),("0","0"))

    def test_mismatched_release_blocks(self):
        with TemporaryDirectory() as tmp, contextlib.chdir(tmp):
            Path("07").mkdir()
            with contextlib.chdir("07"):
                mini_project()
                with open("../01-02/release.tsv","a") as f:
                    f.write("extra\tleaf\t100\tPASS\n")
                with self.assertRaises(ValueError):
                    quantify.libraries()


if __name__=="__main__":
    unittest.main()
