import importlib.util,math,tempfile,unittest
from pathlib import Path
spec=importlib.util.spec_from_file_location('scientific_completion',Path(__file__).resolve().parents[1]/'lib/scientific_completion.py')
s=importlib.util.module_from_spec(spec);spec.loader.exec_module(s)
class ScientificTests(unittest.TestCase):
 def test_exact_tail_exhaustive(self):
  for N in range(1,13):
   for K in range(N+1):
    for n in range(N+1):
     for k in range(min(K,n)+2):
      expected=sum(math.comb(K,i)*math.comb(N-K,n-i)/math.comb(N,n) for i in range(max(k,0,n-(N-K)),min(K,n)+1))
      self.assertAlmostEqual(s.hyper_sf(k,N,K,n),expected,places=11)
 def test_bh_includes_zero_hit_hypotheses(self):
  terms={'hit':{'a','b','c'},'zero':{'d','e','f'}}
  rows=s.ora({'a','b','c'},set('abcdefghi'),terms,{})
  self.assertEqual(len(rows),2);self.assertEqual(next(r for r in rows if r['term_id']=='zero')['pvalue'],1.)
  hit=next(r for r in rows if r['term_id']=='hit');self.assertAlmostEqual(hit['padj_BH'],hit['pvalue']*2)
 def test_foreground_restricted_to_targetable(self):
  rows=s.ora({'a','OUT'},set('abcd'),{'T':set('abcdOUT')},{})
  self.assertEqual(rows[0]['foreground_size'],1);self.assertEqual(rows[0]['universe_size'],4)
 def test_genome_case_wrap(self):
  with tempfile.TemporaryDirectory() as t:
   a=Path(t)/'a';b=Path(t)/'b';a.write_text('>chr1 test\nacg\ntt\n');b.write_text('>chr1\nACGTT\n')
   self.assertEqual(s.normalized_genome(a),s.normalized_genome(b))
 def test_priority_excludes_other_conditions_and_duplicate_counts(self):
  p=dict(feature_id='m1',gene_id='g1',transcript_id='t1',sequence='ACGT',comparison='D_vs_L',direction='UP',padj='0.01',log2FoldChange='2',n_tools='2')
  d=dict(feature_id='m1',gene_id='g1',transcript_id='t1',mature_sequence='ACGT',within_compared_conditions='NO',direction='UP',category='0',sample='S1',cleavage_position='9')
  self.assertEqual(s.priority([p],[d])[0]['priority_group'],'P3')
  d['within_compared_conditions']='YES';r=s.priority([p],[d,d])[0]
  self.assertEqual(r['priority_group'],'P1');self.assertEqual(r['n_unique_cleavage_sites'],1);self.assertEqual(r['n_degradome_libraries'],1)
 def test_priority_no_sequence_or_transcript_transfer(self):
  p=dict(feature_id='m1',gene_id='g1',transcript_id='t1',sequence='ACGT',comparison='D_vs_L',direction='UP',padj='0.01',log2FoldChange='2',n_tools='1')
  d=dict(feature_id='m1',gene_id='g1',transcript_id='t2',mature_sequence='ACGT',within_compared_conditions='YES',direction='UP',category='0',sample='S1',cleavage_position='9')
  self.assertEqual(s.priority([p],[d])[0]['priority_group'],'P4')
  d['transcript_id']='t1';d['mature_sequence']='OTHER';self.assertEqual(s.priority([p],[d])[0]['priority_group'],'P4')
 def test_hypergeometric_boundary_regression(self):
  self.assertAlmostEqual(s.hyper_sf(8,10,9,9),1.)
  self.assertEqual(s.hyper_sf(0,10,3,0),1.)
 def test_annotation_covered_background_root_is_not_enriched(self):
  raw=set('abcdefghij');annotated=set('abcde');fg=set('abcd')
  rr=s.ora(fg&annotated,raw&annotated,{'root':annotated},{})
  self.assertEqual(rr[0]['pvalue'],1.0);self.assertEqual(rr[0]['universe_size'],5)
if __name__=='__main__':unittest.main()
