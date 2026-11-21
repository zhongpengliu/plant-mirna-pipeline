import unittest
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
from unified_alignment import parse_summary,sam_counts
class BackendRegression(unittest.TestCase):
 def test_suppressed_is_not_unique_mapping(self):
  d=parse_summary('# reads processed: 20\n# reads with at least one alignment: 13 (65%)\n# reads with alignments suppressed due to -m: 3 (15%)')
  self.assertEqual(d['mapped'],10)
 def test_missing_summary_fails(self):
  with self.assertRaises(RuntimeError):parse_summary('no fields')
 def test_legacy_summary(self):
  self.assertEqual(parse_summary('# reads processed: 20\n# reads with at least one reported alignment: 13 (65%)')['mapped'],13)
 def test_sam_actual_count(self):
  s='q1\t0\tref\t2\t255\t4M\t*\t0\t0\tACGT\tIIII'
  d,_=sam_counts([s]);self.assertEqual(len(d),1)
if __name__=='__main__':unittest.main()
