"""用合成数据独立检查建库判定和技术放行。"""
import unittest

from auto_decision import decide, documented_fixed, freeze
from structure import structure_call, supports, strength


def votes(n=90, total=100, nref=3, agree=2, pair="00"):
    return dict(gap5=pair[0], gap3=pair[1], ref_reads=total, mode_reads=n,
                ref_sequences=nref, mode_sequences=agree, mode_pct=100*n/total if total else 0,
                zero_reads=n if pair=="00" else 0, zero_refs=nref if pair=="00" else 0,
                four_reads=n if pair=="44" else 0, four_refs=nref if pair=="44" else 0,
                drop_top="NA")


def call(b=None, c=None, declared="auto", mode="auto", grade="PASS", length=51, failure="",
         observed=None, tested=True, source=""):
    b, c = b or votes(), c or votes()
    row = dict(sample="test", library_mode=mode, adapter_3p=declared, structure_source=source)
    status, evidence = structure_call(b, c, grade, documented_fixed(row))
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
        for evidence in [votes(50), votes(29,29), votes(nref=1,agree=1), votes(nref=4), votes(pair="01")]:
            self.assertEqual(call(b=evidence)["status"], "FAIL")
            self.assertEqual(call(c=evidence)["status"], "FAIL")
        for grade in ("WARN","HOLD"):
            self.assertEqual(call(grade=grade)["status"], "FAIL")

    def test_strict_majorities_and_strength(self):
        for n in (51, 89, 90, 100):
            self.assertEqual(call(votes(n), votes(n))["status"], "PASS")
        self.assertEqual(strength(votes(8999,10000)), "ZERO_GAP")
        self.assertEqual(strength(votes(90)), "STRONG_ZERO")
        self.assertEqual(call(votes(16,30,nref=2),votes(89))["status"],"PASS")
        self.assertEqual(call(votes(15,30))["status"], "FAIL")
        self.assertEqual(call(votes(nref=6,agree=3))["status"],"FAIL")
        self.assertEqual(call(votes(0,0,0,0))["status"],"FAIL")

    def test_no_zero_percentage_without_support(self):
        empty = votes(0,0,0,0)
        r = call(empty, empty, "CGACGATTCTCACAGTAGTG", "fixed_adapter", source="provider")
        self.assertEqual(r["status"], "PASS")
        for part in ("B", "C"):
            self.assertEqual(r[part+"_strength"], "SPARSE")
            for col in ("gap", "pct", "support", "ref_majority"):
                self.assertEqual(r[part+"_"+col], "NA")

    def test_diagnostic_trial_never_releases_by_itself(self):
        weak = dict(votes(48),prefix="ACGTGCTAGACA",extension="CGG")
        plan = freeze(dict(declared="AUTO",requested_mode="auto"),weak)
        self.assertEqual((plan["mode"],plan["blocked"]),("probe_only","-"))
        self.assertEqual(call(weak, votes())["reason"],"STRUCTURE_UNRESOLVED")
        self.assertEqual(call(votes(), votes(pair="44"))["reason"],"BC_STRUCTURE_CONFLICT")
        self.assertEqual(call(votes(pair="44"), votes())["reason"],"BC_STRUCTURE_CONFLICT")

    def test_mixed_and_dominant_conflicts(self):
        mixed = dict(votes(70),four_reads=30,four_refs=2)
        self.assertEqual(call(mixed,mixed)["reason"],"MIXED_0_4_GAPS")
        flip = dict(votes(80),drop_top="0/1")
        self.assertEqual(call(flip,flip)["reason"],"DOMINANT_REFERENCE_CONFLICT")
        self.assertEqual(call(flip,votes())["status"],"PASS")
        self.assertEqual(call(flip,dict(flip,drop_top="NO_MAJORITY"))["status"],"PASS")

    def test_documented_sparse_only(self):
        known = dict(mode="fixed_adapter",declared="CGACGATTCTCACAGTAGTG")
        sparse = votes(5,5,1,1)
        self.assertEqual(call(sparse,sparse,**known)["status"],"FAIL")
        self.assertEqual(call(sparse,sparse,source="guess",**known)["status"],"FAIL")
        for source in ("kit_manual", "provider"):
            self.assertEqual(call(sparse,votes(),source=source,**known)["decision"],"documented_fixed_bc")
            self.assertEqual(call(sparse,votes(49),source=source,**known)["status"],"FAIL")
            self.assertEqual(call(sparse,votes(5,5,1,1,"44"),source=source,**known)["status"],"FAIL")
            self.assertEqual(call(sparse,sparse,source=source)["status"],"FAIL")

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
