"""在 06 锁定的 Pixi 环境运行。用人工窗口测试顺序、渲染、漏图和不可评分情况。"""
import csv
import subprocess
import unittest
from dataclasses import replace
from pathlib import Path
from shutil import which
from tempfile import TemporaryDirectory

from check_plots import check, check_pdf
from plot_arms import Plot, draw, expected
from prepare import scoring_copy
from tables import table, write


def inputs(folder, names=("leaf_9","P02","Z1"), bad=None):
    """不同于生产编号的模拟前体。最后一个为无效结构，评分顺序与 FASTA 相反。"""
    refs, out = folder/"inputs", folder/"mirscore"
    refs.mkdir()
    for kind in ("RNAplots","strucVis"):
        for status in ("passed","failed"):
            (out/kind/status).mkdir(parents=True)
    stem = "TGTATCAGTTGACTGGACGTACCTAGCATACC"
    seq = stem + "TTAATAA" + stem.translate(str.maketrans("ACGT","TGCA"))[::-1]
    a, b = seq[:21], seq[-22:]
    ids, scores = [], []
    with (refs/"mature.fa").open("x") as m, (refs/"hairpin.fa").open("x") as h:
        for i,k in enumerate(names):
            pos = len(seq)-len(b)+1
            ids.append({"mirscore_id":k,"length":len(seq),"5p_pos":1,"3p_pos":pos})
            m.write(f">{k}-3p\n{b}\n>{k}-5p\n{a}\n")
            h.write(f">{k}\n{seq}\n")
            invalid = i == len(names)-1
            x,y = (a,1,21), (b,pos,len(seq))
            if i%2:
                x,y = y,x
            scores.append(dict(name=k,precSeq=seq,precLen=len(seq),
                mStart=x[1],mStop=x[2],mSeq=x[0],msStart=y[1],msStop=y[2],msSeq=y[0],
                mReads="NA" if invalid else 6, msReads="NA" if invalid else 6,
                totReads="NA" if invalid else 12, result="Fail" if invalid else "Pass",
                flags="Hairpin structure invalid" if invalid else "NA"))
    write(refs/"id_map.tsv",ids)
    if bad:
        bad(scores)
    with (out/"miRScore_results.csv").open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=scores[0])
        w.writeheader()
        w.writerows(reversed(scores))


class Plots(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def test_scoring_source(self):
        scoring_copy(self.root)
        raw = Path(which("miRScore")).read_text()
        copy = (self.root/"miRScore_scoring.py").read_text()
        # 恢复两处绘图调整后逐字比较源代码，特别核对评分段。
        restored = copy.replace('cmd="perl ../strucVis_layout.pl -b ', 'cmd="strucVis -b ')
        self.assertEqual(raw.split('swap_mirnas("Results.csv")')[0],copy.split('swap_mirnas("Results.csv")')[0])
        restored = restored.replace('if "Hairpin structure invalid" not in mirna_dict[x][11].split(";"):',
                                    'if mirna_dict[x][11]!="Hairpin structure invalid":')
        self.assertEqual(raw.split("    #Create RNAplots depicting")[0], restored.split("    # RNAplots:")[0])
        self.assertEqual(raw.split("#Remove unecessary")[1], copy.split("#Remove unecessary")[1])
        vis = Path(which("strucVis")).read_text().splitlines()
        layout = (self.root/"strucVis_layout.pl").read_text().splitlines()
        changed = [(a,b) for a,b in zip(vis,layout,strict=True) if a!=b]
        self.assertEqual(len(changed),1)
        self.assertIn("$legend_string",changed[0][0])
        self.assertIn("translate",changed[0][1])
        compile(copy,"miRScore_scoring.py","exec")
        with self.assertRaises(FileExistsError):
            scoring_copy(self.root)

    def test_multiple_flags(self):
        flags = ["More than 5 mismatches in duplex;Hairpin structure invalid",
                 "Hairpin structure invalid;another flag", "Not a Hairpin structure invalid"]
        for i,flag in enumerate(flags):
            with TemporaryDirectory() as path:
                inputs(Path(path),bad=lambda a:a[-1].update(flags=flag))
                if i<2:
                    self.assertFalse(list(expected(Path(path)))[-1].m_side)
                else:
                    with self.assertRaises(ValueError):
                        list(expected(Path(path)))

    def test_long_duplex_colours(self):
        stem = "ACGCGATCTTGCTAGT" * 16
        seq = stem + "TTAAATT" + stem.translate(str.maketrans("ACGT","TGCA"))[::-1]
        r = Plot("long_hairpin",seq,"Fail","5p",(51,71),(len(seq)-70,len(seq)-50))
        file = self.root/"long.pdf"
        draw(r,file)
        check_pdf(file,r,"RNAplots")
        # 只改预期着色次序，保持图例文字匹配，防止把相邻臂的颜色误当作目标臂。
        from check_plots import colours, decode, ET
        page = ET.fromstring(decode(file,"txtwrite","-dTextFormat=0","-r144"))
        chars = list(page.iter("char"))[-len(seq):]
        pixels = decode(file,"ppmraw","-r144")[-1584*1584*3:]
        with self.assertRaisesRegex(ValueError,"着色"):
            colours(replace(r,m=r.ms,ms=r.m),chars,pixels,1584)

    def test_order_ties_and_colour(self):
        inputs(self.root)
        items = list(expected(self.root))
        self.assertEqual([i.m_side for i in items], ["5p","3p",""])
        for item in items[:2]:
            pdf = self.root/"mirscore"/item.file("RNAplots")
            draw(item,pdf)
            check_pdf(pdf,item,"RNAplots")
            with self.assertRaises(ValueError):
                check_pdf(pdf,replace(item,m=item.ms,ms=item.m),"RNAplots")
            with self.assertRaises(ValueError):
                check_pdf(pdf,replace(item,name="another"),"RNAplots")
            with self.assertRaises(ValueError):
                check_pdf(pdf,replace(item,seq=item.seq[:-1]),"RNAplots")
            with self.assertRaises(FileExistsError):
                draw(item,pdf)

    def test_invalid_only(self):
        inputs(self.root,("solo",))
        report = self.root/"check.tsv"
        check(self.root,report)
        self.assertEqual([r["status"] for r in table(report)],["NOT_DRAWN"]*2)
        with self.assertRaises(FileExistsError):
            check(self.root,report)
        (self.root/"mirscore/RNAplots/failed/extra.pdf").touch()
        with self.assertRaises(ValueError):
            check(self.root)

    def test_missing_blank_and_truncated(self):
        inputs(self.root,("q","r"))
        with self.assertRaises(ValueError):
            check(self.root,self.root/"check.tsv")
        self.assertEqual(sum(r["status"] == "FAIL" for r in table(self.root/"check.tsv")),2)
        item = next(expected(self.root))
        blank = self.root/"blank.pdf"
        subprocess.run(["ps2pdf","-dDEVICEWIDTHPOINTS=792","-dDEVICEHEIGHTPOINTS=792",
                        "-dFIXEDMEDIA","-",str(blank)],input=b"%!PS\nshowpage\n",check=True)
        with self.assertRaisesRegex(ValueError,"空白"):
            check_pdf(blank,item,"RNAplots")
        broken = self.root/"broken.pdf"
        broken.write_bytes(blank.read_bytes()[:120])
        with self.assertRaisesRegex(ValueError,"不完整"):
            check_pdf(broken,item,"strucVis")

    def test_corrupt_score(self):
        changes = [lambda a: a.pop(),lambda a: a.append(a[0]),
                   lambda a: a[1].update(msStart=2),lambda a: a[0].update(precSeq="AC"),
                   lambda a: a[-1].update(result="Pass"),lambda a: a[-1].update(totReads=1),
                   lambda a: a[0].update(mReads=1)]
        for i, change in enumerate(changes):
            with self.subTest(case=i), TemporaryDirectory() as d:
                inputs(Path(d),bad=change)
                with self.assertRaises(ValueError):
                    list(expected(Path(d)))


if __name__ == "__main__":
    unittest.main()
