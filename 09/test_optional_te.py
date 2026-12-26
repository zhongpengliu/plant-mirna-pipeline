"""用合成行核对 09a。TE 注释可选，序列和表达证据仍必须一致。"""
import unittest
from unittest.mock import patch

from prepare import guides


class OptionalTE(unittest.TestCase):
    def test_guides(self):
        row = dict(sequence_id="q", sequence="ACGT"*5, length="20", sequence_grade="S1",
                   detection="DETECTED", clean_total="12", detected_libraries="2",
                   families="", arms="5p", locus_grades="L1", te="not_assessed")
        for note in ({}, {"classified_te_overlap":"NA"}, {"classified_te_overlap":"TRUE"},
                     {"classified_te_overlap":"FALSE"}):
            with self.subTest(note=note), patch("prepare.rows", side_effect=([row], [dict(row, scope="TEST", **note)])):
                result, = guides()
                self.assertEqual(result["classified_te"], note.get("classified_te_overlap", "NA"))
                self.assertEqual(result["sequence"], row["sequence"])
        for bad in ({"classified_te_overlap":"bad"}, {"clean_total":"9"}, {"sequence":"T"*20}):
            with self.subTest(bad=bad), patch("prepare.rows", side_effect=([row], [dict(row, scope="TEST", **bad)])):
                with self.assertRaises(ValueError):
                    guides()
