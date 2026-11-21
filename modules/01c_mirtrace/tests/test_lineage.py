import collections,csv,gzip,json,os,sys,tempfile,unittest
from contextlib import contextmanager
from pathlib import Path
@contextmanager
def retained_fixture_dir():yield tempfile.mkdtemp(prefix='lineage-fixture-')
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
from lineage_contract import *
from lineage_audit import scan_raw,host_query
RULES={'core_nt':20,'entropy_flag_below':1.2,'max_base_fraction_flag_above':0.8,'tandem_max_period':4,'repeat_fraction_flag_above':0.8,'quality_flag_q':20,'host_max_mismatches':1,'host_loci_cap':2}
class Unit(unittest.TestCase):
 def test_periodic_high_entropy_is_flag_not_umi(self):self.assertTrue(complexity('ACGT'*5,RULES))
 def test_mixed_sequence(self):self.assertFalse(complexity('TTAAAGGGAATTTGCGACTGT',RULES))
 def test_low_complexity_host_compatibility_not_external(self):self.assertEqual(host_state([{'mismatches':0}]),'EXACT_ONE_OBSERVED_BEST_LOCUS')
 def test_no_host_hit_not_exogenous(self):self.assertIn('NOT_PROOF',host_state([]))
 def test_multimapping_not_unique(self):self.assertIn('MULTIPLE',host_state([{'mismatches':0},{'mismatches':0}]))
 def test_adapter_segment_flag_only(self):self.assertGreaterEqual(adapter_overlap('TTAAAGGGAATTTGCGACTGTTGAATTCTCGGGTGCCAAGG','TGGAATTCTCGGGTGCCAAGG',10),10)
 def test_duplicate_suspect_read_ID_fails(self):
  with tempfile.TemporaryDirectory() as d:
   d=Path(d);s='TTAAAGGGAATTTGCGACTG';p=d/'raw.fq';p.write_text(('@SAME\n'+s+'\n+\n'+'I'*20+'\n')*2)
   with self.assertRaises(AuditError):scan_raw(({'sample':'X','raw':str(p),'phred_offset':33},{s:{'clade':'Y','family':'F'}},{s:[s]},d/'r.tsv.gz',RULES))
class InstalledTools(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
  config=os.environ.get('LINEAGE_TEST_CONFIG')
  if not config:raise unittest.SkipTest('real installed tools are exercised in Slurm preflight, not assumed present on box')
  cls.c=json.loads(Path(config).read_text())
 def test_real_bowtie_reverse_and_multi_core_full(self):
  with retained_fixture_dir() as d:
   d=Path(d);s='TTAAAGGGAATTTGCGACTG';genome=d/'host.fa';genome.write_text('>A\n'+s+'GGGGGG'+s+'CCCCCC'+rc('CACAGCTCCCATCTCAGAAC')+'\n');prefix=d/'idx';run([self.c['tools']['bowtie_build'],'--quiet',genome,prefix],d/'build.log');c=dict(self.c,host_index=str(prefix),cpus=1);c['rules']=RULES;h=host_query(c,{s,s+'ACACAC','CACAGCTCCCATCTCAGAAC'},d);self.assertEqual(len(h[s]),2);self.assertFalse(h[s+'ACACAC']);self.assertTrue(any(x['strand']=='-' for x in h['CACAGCTCCCATCTCAGAAC']))
 def test_real_mirtrace_Q20_and_adapter_export(self):
  # This fixture tests actual preprocessing/classification, not a score stub.
  with retained_fixture_dir() as d:
   d=Path(d);s='TTAAAGGGAATTTGCGACTGTT';seq=s+'TGGAATTCTCGGGTGCCAAGG';p=d/'synthetic.fq';p.write_text('@high\n'+seq+'\n+\n'+'I'*len(seq)+'\n@low\n'+seq+'\n+\n'+'!'*len(seq)+'\n');out=d/'trace';run([self.c['tools']['java'],'-Xms1024m','-Xmx1024m','-jar',self.c['tools']['mirtrace_jar'],'qc','--species',self.c['species'],'--adapter','TGGAATTCTCGGGTGCCAAGG','--protocol','illumina','--write-fasta','--output-dir',out,p],d/'trace.log');j=json.loads((out/'mirtrace-results.json').read_text());self.assertEqual(j['minPhredScore'],0);self.assertEqual(j['results'][0]['stats']['allSeqsCount'],2);self.assertEqual(sum(j['results'][0]['stats']['statsClades']),1);seqs=list(fasta(out/'qc_passed_reads.all.collapsed/synthetic.fasta'));self.assertTrue(any(x==s and 'clade:fish' in h for h,x in seqs))

if __name__=="__main__":unittest.main()
