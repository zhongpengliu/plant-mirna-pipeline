"""用独立合成读段核对判定门槛、错误边界、异常质量和文库间隔。"""
import gzip
import importlib
import random
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from boundary import choose, confirm, evaluate, grade, locate
from fastq_io import write_table
from project import MIRNA_PANEL
from structure import reference_gaps, structure_call
from trial import trial

v = importlib.import_module("01b_validate")
MOTIF = "CGACGATTCTCACAGTAGTGCGCATGTACGGCCGTTCAGTTC"
SEED = dict(left="TACGACG", offset=5, anchor=MOTIF[5:17])


def make_hits(n):
    rng = random.Random(31)
    return [("".join(rng.choices("ACGT", k=21)).encode()+MOTIF.encode(), b"I"*63, 26, ())
            for _ in range(n)]


class TestBoundary(unittest.TestCase):
    def test_limits(self):
        self.assertEqual(grade(80, 80, 95, 1000, 5, 3), "PASS")
        self.assertEqual(grade(50, 50, 90, 200, 10, 5), "WARN")
        for i in range(6):
            score = [50, 50, 90, 200, 10, 5]
            score[i] += -0.01 if i < 4 else 0.01
            self.assertEqual(grade(*score), "HOLD")
        b = dict(S_pct="98", E_pct="99", F_pct="99", grade="PASS")
        c = dict(S_pct=94, E_pct=99, F_pct=99, grade="PASS", backgrounds=1000, bias_pp=0)
        self.assertEqual(confirm(b, c), ("WARN", 4.0))
        self.assertEqual(confirm(b, dict(c, F_pct=93))[0], "HOLD")

    def test_zero_and_one(self):
        hits = make_hits(1200)
        trials = evaluate(hits, 1200, SEED, range(-2, 3))
        self.assertEqual(choose(trials)["shift"], 0)
        self.assertEqual(choose(trials)["grade"], "PASS")
        self.assertIsNone(choose([trials[2], trials[2]]))
        # 假设预测器漏报首位，锚点随预测向右移动 1 nt。
        late = dict(left="A"+MOTIF[:6], offset=5, anchor=MOTIF[6:18])
        moved = [(s, q, p+1, k) for s, q, p, k in hits]
        self.assertEqual(choose(evaluate(moved, 1200, late, range(-2, 3)))["shift"], -1)
        early = dict(left="TTA"+MOTIF[:4], offset=5, anchor=MOTIF[4:16])
        moved = [(s, q, p-1, k) for s, q, p, k in hits]
        self.assertEqual(choose(evaluate(moved, 1200, early, range(-2, 3)))["shift"], 1)

    def test_votes(self):
        hits = make_hits(1200)
        for j in range(240):
            s, q, p, k = hits[j]
            if j % 2:
                s = s[:21]+b"N"+s[22:]
            else:
                q = q[:21]+b"4"+q[22:]  # Q19
            hits[j] = s, q, p, k
        s, q, p, k = hits[240]
        hits[240] = s, q[:21]+b"5"+q[22:], p, k  # Q20
        row, = evaluate(hits, 1500, SEED, [0])
        self.assertEqual((row["hits"], row["eligible"], row["matches"]), (1200, 960, 960))
        self.assertEqual((row["S_pct"], row["E_pct"], row["F_pct"]), (80, 80, 100))
        self.assertEqual(row["grade"], "WARN")
        self.assertEqual(evaluate([hits[-1]]*1200, 1200, SEED, [0])[0]["grade"], "HOLD")

    def test_merge_only_same_position(self):
        hits = make_hits(1250)
        late = dict(left="A"+MOTIF[:6], offset=5, anchor=MOTIF[6:18])
        moved = [(s, q, p+1, k) for s, q, p, k in hits]
        data = {0: (None, hits), 1: (None, moved)}
        rows = [dict(m, family=i) for i, c in enumerate([SEED, late])
                for m in evaluate(data[i][1], 1250, c, range(-2, 3))]
        self.assertEqual(choose(rows, [SEED, late], data)["shift"], -1)
        other = next(r for r in rows if r["grade"]=="PASS" and r["family"]==0)
        other["shift"] = 1
        self.assertIsNone(choose(rows, [SEED, late], data))
        other.update(shift=0, grade="WARN", prefix="T" + other["prefix"])
        self.assertIsNone(choose(rows, [SEED, late], data))
        self.assertIsNone(choose([other]))

    def test_conflicting_sources(self):
        hits = make_hits(1200)
        hits = [(s[:21]+b"A"+s[21:], q+b"I", p+1, ("I","1","F","2")) for s,q,p,_ in hits]
        data = {0: ({hits[0][3]:1200, ("I","2","F","2"):40000}, hits)}
        winner = dict(prefix=MOTIF[:17], ref_reads=0, ref_sequences=0, mode_reads=0, gap5=0, gap3=0)
        rows = list(v.source_checks("X", [SEED], data, winner))
        self.assertEqual([r["conflict"] for r in rows], [1])

    def test_trial_includes_zero_and_unmatched(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            plan = dict(adapter_3p=MOTIF[:21], mode="fixed_adapter", overlap=8, error_rate=0.1)
            with gzip.open(folder/"C.fq.gz","wt") as out:
                for i, seq in enumerate([MOTIF, "A"*51, "C"*19+MOTIF[:21]]):
                    print(f"@id{i}",seq,"+","I"*len(seq),sep="\n",file=out)
            r = trial("X", folder/"C.fq.gz", folder, plan, 3)
            self.assertEqual((r["matched"], r["untrimmed"], r["zero_nt"]), (2,1,1))
            with self.assertRaisesRegex(ValueError, "PARAMETER_CONFLICT"):
                trial("X", folder/"C.fq.gz", folder, dict(plan,overlap=7), 3)

    def test_structure(self):
        refs = MIRNA_PANEL.read_bytes().splitlines()[1::2]
        hits = [(s+MOTIF.encode(), b"I"*70, len(s)+5, ()) for s in refs]
        gaps = reference_gaps(hits, -5)
        b = dict(gaps, shift=0)
        self.assertEqual(structure_call(b, gaps, "PASS"), ("PASS", "ZERO_GAP"))
        self.assertEqual(structure_call(b, dict(gaps, gap3=1), "PASS")[0], "FAIL")
        self.assertEqual(structure_call(b, dict(gaps, ref_reads=1), "PASS")[0], "FAIL")
        fixed = [(b"TTTT"+s+b"ACGT"+MOTIF.encode(), b"I"*80, len(s)+13, ()) for s in refs]
        g = reference_gaps(fixed, -5)
        self.assertEqual((g["gap5"], g["gap3"]), (4, 4))
        self.assertEqual(structure_call(g, g, "PASS"), ("PASS", "FOUR_BASE_GAPS"))

    def test_two_isolated_jobs(self):
        with tempfile.TemporaryDirectory() as tmp:
            a, b, c = [Path(tmp)/p for p in "ABC"]
            (a / "X").mkdir(parents=True)
            b.mkdir()
            c.mkdir()
            write_table(a/"predictions.tsv", [dict(sample="X", DNApi="-", FindAdapt=MOTIF[:12],
                        log_flag="OK", phase5=0, phase3=1, declared="AUTO", requested_mode="auto")])
            write_table(a/"candidates.tsv", [dict(sample="X", sources="FindAdapt", **SEED)])
            write_table(a/"sampling.tsv", [dict(sample="X", instrument="I", run="1", flowcell="F",
                                                lane="1", B=1201, C=1201)])
            with patch.object(v, "A", a), patch.object(v, "B", b), patch.object(v, "C", c):
                for part in "BC":
                    path = a/"X"/f"{part}.fq.gz"
                    with gzip.open(path, "wb") as f:
                        refs = MIRNA_PANEL.read_bytes().splitlines()[1::2]
                        for i, (s, q, _, _) in enumerate(make_hits(1200)):
                            if i < 90:
                                s = refs[i] + MOTIF.encode()
                            q = b"I"*len(s)
                            f.write(f"@I:1:F:1:2:3:{i}\n".encode()+s+b"\n+\n"+q+b"\n")
                        s = SEED["anchor"].encode()*2
                        f.write(b"@I:1:F:1:2:3:1200\n"+s+b"\n+\n"+b"I"*len(s)+b"\n")
                    self.assertEqual(len(locate(path, SEED["anchor"])[1]), 1200)
                    # B 运行时不存在 C 文件，C 运行时不需要读取 B 的 FASTQ。
                    v.main(part)
                    if part == "B":
                        path.rename(path.with_suffix(".used"))
                self.assertEqual(len(v.table(b/"boundary_tests.tsv")), 5)
                self.assertEqual(len(v.table(c/"metrics.tsv")), 1)
                self.assertEqual(v.table(c/"adapter_detection.tsv")[0]["adapter"], "PASS")
                self.assertEqual(v.table(c/"library_structure.tsv")[0]["structure"], "PASS")
                self.assertEqual(v.table(b/"decisions.tsv")[0]["phase_check"], "DISAGREE")
                self.assertEqual(v.table(c/"trial.tsv")[0]["adapter_3p"], MOTIF[:17])
