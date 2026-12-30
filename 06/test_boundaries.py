"""06c 模拟双臂和生物学文库。每组测试只在临时目录写入。"""
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from boundaries import SHIFTS, decision, neighborhoods, resolve
from grade import call_locus, check_window, grade
from tables import write


def model(key, shift=0, strand="+"):
    # 改变星链的 3′ 末端，优势 3p 不变。正负链使用镜像坐标。
    a, b, c, d = 12, 32+shift, 81, 101
    if strand == "-":
        a, b, c, d = 201-b, 201-a, 201-d, 201-c
    return dict(duplex_id=key, locus_id="L"+key, chrom="chr-X", strand=strand,
                result="Pass", exact_n=2, strict_n=2, long_review=0, stable=1,
                dominant="3p", guide_seq="ATT"*7, dominant_nt=21, window_length=110,
                window_sensitive=0, anchored_n=2, placed_n=2,
                **{"5p_start":a,"5p_end":b,"3p_start":c,"3p_end":d,"5p_nc":"","3p_nc":""})


def chain(keys, strand="+"):
    pairs = {k:model(k, i, strand) for i,k in enumerate(keys)}
    loci = {r["locus_id"]:dict(duplexes=k, duplex_count=1, conflict_id="C-A", chrom=r["chrom"], strand=strand)
            for k,r in pairs.items()}
    links = [dict(duplex_a=x,duplex_b=y,locus_a="L"+x,locus_b="L"+y,
                  same_locus="0",conflict_id="C-A",relation="within_1nt",
                  **dict(zip(SHIFTS, [0,1,0,0]))) for x,y in zip(keys, keys[1:])]
    return pairs, loci, links


def read_edges(pairs, loci, rows):
    with TemporaryDirectory() as temp:
        path = Path(temp)/"relations.tsv"
        fields = ["duplex_a","duplex_b","locus_a","locus_b","relation","same_locus","conflict_id",*SHIFTS]
        write(path, rows, fields)
        return neighborhoods(pairs, loci, path)


class Boundaries(unittest.TestCase):
    def test_fail_addition_and_reordering(self):
        for strand, ids in [("+",["R4","08","left"]), ("-",["q","k5","F","0x"])]:
            pairs, loci, rows = chain(ids, strand)
            for key in (ids[0], *ids[2:]):
                pairs[key].update(result="Fail", exact_n=5, strict_n=5)
            for order in (rows, rows[::-1]):
                near = read_edges(dict(reversed(list(pairs.items()))), loci, order)
                focus = pairs[ids[1]]
                record = call_locus([focus],"C-A",near,pairs)
                self.assertEqual((record["preferred"],record["tier"],record["candidate_count"]), (ids[1],"Tier1",3))
                self.assertEqual((focus["pass_count"],focus["replicated_count"]),(1,1))
                self.assertEqual(grade(dict(focus, anchored_n=0))[1], "unique_or_strand_limited")
                self.assertEqual(grade(dict(focus, window_sensitive=1))[1], "window_sensitive")

    def test_failed_bridge(self):
        pairs, loci, rows = chain(["oak","ash","fig"])
        pairs["ash"]["result"] = "Fail"
        near = read_edges(pairs,loci,rows)
        for k in ("oak","fig"):
            call_locus([pairs[k]], "C-A", near, pairs)
            self.assertEqual((pairs[k]["tier"],pairs[k]["preferred"]),("Tier1",k))
        bridge = decision([pairs["ash"]], near, pairs)
        self.assertEqual((bridge["boundary"],bridge["preferred"]),("neighbor_only",""))

    def test_all_three_node_outcomes(self):
        # 改变中间节点和两端的状态，核对每条边。远端节点没有否决权。
        pairs, loci, rows = chain(["1","mid","003"])
        near = read_edges(pairs,loci,rows)
        choices = [("Fail",5),("Pass",1),("Pass",2),("NOT_SCORED",0)]
        for config in product(choices,repeat=3):
            for d,(state,count) in zip(pairs.values(),config):
                d.update(result=state,exact_n=count)
            for i,k in enumerate(pairs):
                around = config[max(0,i-1):i+2]
                wins = config[i]==("Pass",2) and around.count(("Pass",2))==1 and ("NOT_SCORED",0) not in around
                call = decision([pairs[k]],near,pairs)
                self.assertEqual(call["preferred"],k if wins else "", (config,k))

    def test_weak_not_scored_and_no_pass(self):
        x, y = model("x"), model("y",1)
        self.assertEqual(resolve([x,dict(y,exact_n=1)]),("one_replicated","x"))
        self.assertEqual(resolve([dict(x,exact_n=1)]),("insufficient_replication",""))
        self.assertEqual(resolve([dict(x,result="Fail"),dict(y,result="Fail")]),("none_pass",""))
        self.assertEqual(resolve([dict(x,result="NOT_SCORED")]),("not_scored",""))
        self.assertEqual(resolve([x,dict(y,result="NOT_SCORED")]),("incomplete",""))
        self.assertEqual(resolve([dict(x,exact_n=3,long_review=1),dict(y,long_review=1,exact_n=4)]),
                         ("one_replicated","y"))

    def test_direct_guide_and_star(self):
        for strand in ("+","-"):
            x, y = model("x",strand=strand), model("y",1,strand)
            y["locus_id"] = x["locus_id"]
            near = {"x":{"x","y"}, "y":{"x","y"}}
            def call():
                return decision([x,y], near, {"x":x,"y":y})
            self.assertEqual((call()["boundary"],call()["guide_difference"]),("multiple_3prime","star_only"))
            y["guide_seq"] += "A"
            y["3p_end" if strand=="+" else "3p_start"] += 1 if strand=="+" else -1
            self.assertEqual(call()["guide_difference"],"guide_3prime")
            y["3p_start" if strand=="+" else "3p_end"] += 1 if strand=="+" else -1
            self.assertEqual((call()["boundary"],call()["guide_difference"]),("multiple_5prime","guide_5prime"))
            y["dominant"] = "5p"
            self.assertEqual(call()["guide_difference"],"arm_switch")
            y["stable"] = 0
            self.assertEqual(call()["guide_difference"],"arm_uncertain")
            self.assertEqual(call()["preferred"],"")

    def test_empty_edges_and_separate_contigs(self):
        x, y = model("x"), dict(model("y"),chrom="another")
        loci = {d["locus_id"]:dict(duplex_count=1,duplexes=d["duplex_id"],strand="+",chrom=d["chrom"],conflict_id="")
                for d in (x,y)}
        near = read_edges({"x":x,"y":y},loci,[])
        self.assertEqual(near,{"x":{"x"},"y":{"y"}})
        self.assertEqual(resolve([x]),("single","x"))

    def test_group_and_edge_integrity(self):
        pairs, loci, rows = chain(["q","j","p"])
        for invalid in (rows[:1], rows + [rows[0]], [dict(rows[0],shift_5p_3end=-1),rows[1]],
                        [dict(rows[0],duplex_b="bad"),rows[1]], [dict(rows[0],conflict_id=""),rows[1]],
                        [dict(rows[0],relation="precursor_only"),rows[1]]):
            with self.assertRaises(ValueError):
                read_edges(pairs,loci,invalid)
        with self.assertRaises(ValueError):
            read_edges(pairs,dict(loci,Lq=dict(loci["Lq"],duplexes="j")),rows)
        with TemporaryDirectory() as temp:
            path = Path(temp)/"missing.tsv"
            with self.assertRaises(FileNotFoundError):
                neighborhoods(pairs,loci,path)
            path.write_text("duplex_a\tduplex_b\n")
            with self.assertRaisesRegex(ValueError,"缺列"):
                neighborhoods(pairs,loci,path)

    def test_library_consistency(self):
        d = dict(model("test"), **{"5p_id":"s","3p_id":"t"})
        w = dict(d,mirscore_id="W",strict_samples="A,B",exact_samples="A,B")
        rows = [dict(sample=s,all_reads="16",near_5p="9",near_3p="3",exact_5p="4",exact_3p="1",
                     strict="1",exact_both="1") for s in ("B","A")]
        check_window(w,rows,d)
        for key, bad in (("result",""),("strict_n",3),("exact_samples","A,A"),("5p_id","bad")):
            with self.assertRaises(ValueError):
                check_window(dict(w, **{key:bad}),rows,d)
        with self.assertRaisesRegex(ValueError,"读数"):
            check_window(w,[rows[0],dict(rows[1],all_reads=17)],d)


if __name__ == "__main__":
    unittest.main()
