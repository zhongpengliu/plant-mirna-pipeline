"""用合成数据独立检查建库判定和技术放行。"""
import unittest

from auto_decision import decide, freeze
from structure import structure_call, supports


def votes(n=90, total=100, nref=3, agree=2, pair="00"):
    return dict(gap5=pair[0], gap3=pair[1], ref_reads=total, mode_reads=n,
                ref_sequences=nref, mode_sequences=agree, mode_pct=100*n/total)


def call(b=None, c=None, declared="auto", mode="auto", grade="PASS", length=51, failure="",
         observed=None, tested=True):
    b, c = b or votes(), c or votes()
    status, evidence = structure_call(b, c, grade)
    row = dict(sample="test", library_mode=mode, adapter_3p=declared)
    summary = dict(fixed_adapter=grade, structure=status, structure_evidence=evidence,
                   observed_tract="CGACGATTCTCACAGTAGTGCGCAT", start_prefix="CGACGATTCTCACAGTA")
    b = dict(b, prefix=summary["start_prefix"], extension=summary["observed_tract"][17:])
    plan = freeze(dict(declared=declared.upper(), requested_mode=mode), b)
    if observed is not None:
        summary["observed_tract"] = observed
    return decide(row, dict(min_len=length), summary, b, c, plan, plan if tested else None, failure)


class Decisions(unittest.TestCase):
    def test_without_diagnostics(self):
        r = call()
        self.assertEqual((r["status"], r["decision"], r["structure_01b"]), ("PASS", "auto_fixed_bc", "PASS"))
        for evidence in [votes(89), votes(29,29), votes(nref=1,agree=1), votes(nref=4), votes(pair="01")]:
            self.assertEqual(call(b=evidence)["status"], "FAIL")
            self.assertEqual(call(c=evidence)["status"], "FAIL")
        for grade in ("WARN","HOLD"):
            self.assertEqual(call(grade=grade)["status"], "FAIL")

    def test_known_or_prediction(self):
        expected = "CGACGATTCTCACAGTAGTG"
        known = call(declared=expected)
        self.assertEqual((known["status"], known["adapter_3p"]), ("PASS",expected))
        mismatch = call(declared="A"*20)
        self.assertEqual(mismatch["reason"], "DECLARED_ADAPTER_CONFLICT")
        self.assertEqual(mismatch["status"], "FAIL")
        self.assertEqual(call(declared=expected, observed=expected[:17])["reason"], "FROZEN_ADAPTER_CONFLICT")
        self.assertEqual(call(tested=False)["reason"], "UNVERIFIED_TRIAL")

    def test_structure_and_read_length(self):
        four = votes(pair="44")
        self.assertFalse(supports(four, ("0","0")))
        self.assertEqual(call(four,four)["reason"],"SUSPECT_4N_OR_UMI")
        self.assertEqual(call(four,four,mode="fixed_adapter_4N")["decision"],"confirmed_4N")
        self.assertEqual(call(mode="fixed_adapter_4N")["status"],"FAIL")
        self.assertEqual(call(mode="umi")["status"],"FAIL")
        self.assertEqual(call(length=21)["status"],"FAIL")
        self.assertEqual(call(mode="adapter_removed", length=21)["status"],"PASS")
        self.assertEqual(call(mode="adapter_removed",declared="A"*19)["status"],"FAIL")
        self.assertEqual(call(failure="raw_failed")["status"],"FAIL")

    def test_public_match_only_after_validation(self):
        from auto_decision import adapter_sequence
        from pathlib import Path
        sequence = Path("references/known_adapters.fa").read_text().splitlines()[1]
        self.assertEqual(adapter_sequence(sequence+"TCTA", sequence[:17], "AUTO"),
                         (sequence, "predicted_catalog"))
        self.assertEqual(adapter_sequence(sequence[:17], sequence[:17], "AUTO")[0], sequence[:17])
