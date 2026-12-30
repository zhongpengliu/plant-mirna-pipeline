"""报告按直接相邻关系筛选，区分有效竞争、间接相连和未评分。"""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from report import render
from tables import table


def hit(key, near, strong, missing=0, group="chain"):
    return dict(sequence_id="S"+key,duplex_id=key,locus_id="L"+key,conflict_id=group,
                candidate_count=len(near),candidate_ids=",".join(near),replicated_count=len(strong),
                replicated_ids=",".join(strong),unscored_count=missing)


def page(folder, hits):
    features = {"S"+k:dict(sequence_id="S"+k,sequence=k,sequence_grade="S2") for k in "ABCX"}
    features["NA"] = dict(sequence_id="NA",sequence="T",sequence_grade="NA")
    target = folder/"report.html"
    render(target, features, hits, {s:dict(library=0) for s in features}, [dict(sample="library")], [])
    text = target.read_text().split('id="records" type="application/json">')[1].split('</script>')[0]
    rows = {r["sequence_id"]:r for r in json.loads(text)["rows"]}
    return rows,table(folder/"boundary.tsv")


class Boundaries(unittest.TestCase):
    def test_chain_across_loci(self):
        # A-B-C 中 B 未达到复现门槛，A 和 C 互不直接竞争。
        hits = [hit("C","BC","C"), hit("A","AB","A"), hit("B","ABC","AC"), hit("X","X","X",group="")]
        with TemporaryDirectory() as tmp:
            rows, selected = page(Path(tmp),hits)
            self.assertEqual({r["sequence_id"] for r in selected},{"SA","SB","SC"})
            self.assertTrue(all(rows[s]["chain"]==rows[s]["boundary"] for s in rows))
            self.assertFalse(any(r["competing"] for r in rows.values()))
            self.assertFalse(rows["NA"]["boundary"])

    def test_effective_incomplete_and_no_neighbors(self):
        for ids,expected in [([hit("B","ABC","AB",1)],False),([hit("B","ABC","AB")],True),
                             ([hit("B","AB","AB",group="")],True),([],False)]:
            with self.subTest(ids=ids),TemporaryDirectory() as tmp:
                rows, selected = page(Path(tmp),ids)
                self.assertEqual(rows["SB"]["competing"],expected)
                self.assertEqual(bool(selected),bool(ids))
                if selected:
                    self.assertEqual(bool(selected[0]["competing_models"]),expected)
