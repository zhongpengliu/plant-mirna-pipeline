import collections,csv,gzip,json,os,sys,tempfile,unittest
from contextlib import contextmanager
from pathlib import Path
@contextmanager
def retained_fixture_dir():yield tempfile.mkdtemp(prefix='lineage-fixture-')
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
from lineage_contract import *
from lineage_impact import scan_clean,index_unique
RULES={'core_nt':20,'entropy_flag_below':1.2,'max_base_fraction_flag_above':0.8,'tandem_max_period':4,'repeat_fraction_flag_above':0.8,'quality_flag_q':20,'host_max_mismatches':1,'host_loci_cap':2}
class Unit(unittest.TestCase):
 def test_adapter_tail_trim(self):self.assertEqual(trim_relation('ACGTTAGCGATCGTACGTATTGGAATTCTCGG','ACGTTAGCGATCGTACGTAT'),('EXACT_SUBSTRING','0'))
 def test_shifted_clean_variant(self):self.assertEqual(trim_relation('GGACGTTAGCGATCGTACGTAT','ACGTTAGCGATCGTACGTAT'),('EXACT_SUBSTRING','2'))
 def test_reverse_complement(self):self.assertEqual(trim_relation('AACGTTAGCGATCGTACGTAT',rc('AACGTTAGCGATCGTACGTAT'))[0],'REVERSE_COMPLEMENT_SUBSTRING')
 def test_diverged_not_silently_zero(self):self.assertEqual(trim_relation('AAAATTTTCCCCGGGG','GATTACA')[0],'SEQUENCE_DIVERGED')
 def test_missing07_pending(self):self.assertFalse(posterior_ready(None))
 def test_partial07_fails_closed(self):
  with self.assertRaises(AuditError):posterior_ready({'files':{},'inputs':[]})
 def test_positive_actual_subset_not_collapsed_total(self):
  k=('ANY_LIBRARY','ACGT');a={k:{'abundance':'7','mature_id':'FEATURE_A'}};out,_=attribution('ANY_LIBRARY',{'ACGT':2},a,{}, {k:7},{'FEATURE_A'},{'FEATURE_A':{'ANY_LIBRARY':'9'}});self.assertEqual(out['ASSIGNED_MAIN'],2)
 def test_negative_actual_present07_unassigned(self):
  out,_=attribution('ANY_LIBRARY',{'ACGT':2},{},{},{('ANY_LIBRARY','ACGT'):3},set(),{});self.assertEqual(out['UNASSIGNED_IN_ACCEPTED_07'],2)
 def test_absent07_sequence_fails_not_zero(self):
  with self.assertRaises(AuditError):attribution('ANY_LIBRARY',{'ACGT':2},{},{},{},set(),{})
 def test_abundance_overclaim_fails(self):
  k=('ANY_LIBRARY','ACGT')
  with self.assertRaises(AuditError):attribution('ANY_LIBRARY',{'ACGT':8},{k:{'abundance':'7','mature_id':'FEATURE_A'}},{},{k:7},{'FEATURE_A'},{'FEATURE_A':{'ANY_LIBRARY':'9'}})
 def test_ambiguity_not_added_to_main(self):
  k=('ANY_LIBRARY','ACGT');o,_=attribution('ANY_LIBRARY',{'ACGT':2},{},{k:{'abundance':'3','possible_mature_ids':'A,B'}},{k:3},{'A'},{ });self.assertNotIn('ASSIGNED_MAIN',o)
 def test_duplicate_count_identity_fails(self):
  with self.assertRaises(AuditError):index_unique([{'id':'x'},{'id':'x'}],lambda r:r['id'])
 def test_raw_to_clean_original_ID_chain(self):
  with tempfile.TemporaryDirectory() as d:
   d=Path(d);core='TTAAAGGGAATTTGCGACTG';raw=d/'raw.fq';clean=d/'clean.fq';raw.write_text('@READ_1 suffix\n'+core+'TGGAATTC\n+\n'+'I'*28+'\n@OTHER\n'+'C'*28+'\n+\n'+'I'*28+'\n');clean.write_text('@READ_1 suffix\n'+core+'\n+\n'+'I'*20+'\n');sample={'sample':'DIFFERENT_NAME','raw':str(raw),'clean':str(clean),'phred_offset':33};p=d/'raw.tsv.gz';table(p,[{'read_id':'READ_1','raw_sequence':core+'TGGAATTC','core':core}],['read_id','raw_sequence','core']);r=scan_clean((sample,p,d/'clean.tsv.gz'));self.assertEqual(r['linked_clean_reads'],1);self.assertEqual(r['diverged_or_reverse_records'],0)

if __name__=="__main__":unittest.main()
