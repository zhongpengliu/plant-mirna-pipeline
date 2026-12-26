"""少量合成例子，检查方向、缺口、跨外显子、异构体以及重复投票。"""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from anchors import project, bond, normalize
from formats import read_targetfinder, read_psrobot, read_srnaminer
from integrate import merge_sites, merge_pairs, shared_bonds


class Coordinates(unittest.TestCase):
    def test_center(self):
        # q 由 3′ 到 5′，右端为第 1 位。20 nt 的第 10 位在 11 列。
        self.assertEqual(project("A"*20, "T"*20, 20, 101), (111, "WC"))
        self.assertEqual(project("A"*12, "T"*12, 15, 2), (7, "WC"))
        self.assertEqual(project("A"*9, "T"*9, 9, 1), ("", "PARTIAL"))
        for base, kind in [("G", "WOBBLE"), ("T", "MISMATCH")]:
            self.assertEqual(project("A"*10 + base + "A"*9, "T"*20, 20, 1), (11, kind))

    def test_gapped(self):
        self.assertEqual(project("-" + "A"*20, "T"*21, 20, 5), (16, "WC"))
        self.assertEqual(project("A"*20, "T-" + "T"*18, 20, 5), (14, "WC"))
        self.assertEqual(project("A"*10 + "-" + "A"*10, "T"*21, 20, 1), ("", "GAP"))
        self.assertEqual(project("A"*20, "T"*10 + "-" + "T"*9, 20, 1), ("", "GAP"))

    def test_junction(self):
        a = dict(chrom="A", strand="+", exons="101-120,401-450")
        b = dict(chrom="A", strand="-", exons="401-450,101-120")
        self.assertEqual(bond(a, 21), "A:+:120>401")
        self.assertEqual(bond(b, 51), "A:-:401>120")
        self.assertNotEqual(bond(a, 21), bond(dict(a, exons="101-119,401-450"), 20))

    def test_formats(self):
        q = "GACGTCAAGAACCATTACGT"
        t = q.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        guide = dict(sequence=q, sequence_id="a", grade="S1")
        tx = dict(chrom="A", strand="+", exons="101-120", transcript_id="t", gene_id="g")
        examples = [
            (read_targetfinder, f"M\tT\t1\t20\t+\t0\t{t}\t{':'*20}\t{q[::-1]}\nNo results for M2\n"),
            (read_psrobot, f">M Score: 0 T\nQuery: 1 {q} 20\n{'|'*20}\nSbjct: 20 {t[::-1]} 1\n"),
            (read_srnaminer, f"M\tT\t1\t1\t20\t0\t{q}\t{t}\t1\t5\n")]
        with TemporaryDirectory() as tmp:
            for i, (reader, text) in enumerate(examples):
                source = Path(tmp) / str(i)
                source.write_text(text)
                hit, = reader(source)
                row = normalize(hit, guide, tx, t)
                self.assertEqual((row["anchor"], row["genomic_bond"]), (11, "A:+:110>111"))
                self.assertEqual(normalize(hit, guide, tx, "C"*20)["eligible"], "NO")
            # sRNAminer 报的是展示列跨度，目标缺口不占转录本坐标。
            src = Path(tmp) / "gap"
            src.write_text(f"M\tT\t1\t1\t20\t1\t{q}\t-{t[1:]}\t1\t5\n")
            hit, = read_srnaminer(src)
            self.assertEqual(hit["end"], 19)
            self.assertEqual(normalize(hit, guide, tx, t[1:])["anchor"], 10)


class Evidence(unittest.TestCase):
    def test_votes(self):
        h = dict(sequence_id="a", grade="S1", gene_id="g", transcript_id="t", eligible="YES",
                 anchor=15, projected_10=15, center="WC", genomic_bond="chr:+:14>15",
                 target_start=5, target_end=24, tool="psRobot", raw_score="2")
        alt = dict(h, transcript_id="iso", anchor=45, projected_10=45, tool="sRNAminer")
        near = dict(h, tool="TargetFinder", anchor=16, projected_10=16, genomic_bond="chr:+:15>16")
        other = dict(h, sequence_id="b", grade="S2")
        bad = dict(h, eligible="NO", tool="TargetFinder")
        sites = list(merge_sites([h, h, alt, near, other, bad]))
        self.assertEqual(len(sites), 4)
        self.assertEqual({s["tier"] for s in sites}, {"T2"})
        self.assertEqual(sum(bool(s["adjacent_1nt"]) for s in sites), 2)
        self.assertEqual(len(list(merge_pairs(sites))), 2)
        guides = dict(a=dict(grade="S1", scope="TEST"), b=dict(grade="S2", scope="LOW"))
        shared, = shared_bonds(sites, guides)
        self.assertEqual((shared["n_guides"], shared["low"], shared["same_tx"]), (2, "b", 1))
        sites = list(merge_sites([h, dict(h, tool="sRNAminer", target_start=4), near]))
        pair, = merge_pairs(sites)
        self.assertEqual((pair["tier"], pair["top_n_tools"], pair["top_sites"]), ("T1", 2, "t@15"))
        nonslicing = dict(h, anchor="", center="MISMATCH")
        site, = merge_sites([nonslicing, dict(nonslicing, tool="sRNAminer")])
        self.assertEqual((site["tier"], site["n_tools"]), ("T3", 2))


if __name__ == "__main__":
    unittest.main()
