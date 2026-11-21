import importlib.util,json,sys,tempfile,unittest
from pathlib import Path
MODULE=Path(__file__).resolve().parents[1]/'lib/collect.py'
# Also works in the development bundle before deployment.
if not MODULE.exists():MODULE=Path(__file__).with_name('collect.py')
spec=importlib.util.spec_from_file_location('report_collect',MODULE);r=importlib.util.module_from_spec(spec);spec.loader.exec_module(r)
class ReportTests(unittest.TestCase):
 def setUp(self):
  self.tmp=tempfile.TemporaryDirectory();self.root=Path(self.tmp.name)/'v9.8.7';self.root.mkdir();(self.root/'config').mkdir();self.data=self.root/'fixture-inputs';self.data.mkdir()
  self.m={'version':self.root.name,'tree':str(self.root),'status':'release_candidate','do_not_start':[],'main_analysis':{'differential_routes':['from_03']}}
  r.dump(self.root/'config/mainline.json',self.m)
  self.c={'schema_version':1,'producer_version':self.root.name,'producer_sha256':{},'modules':[],'expected':{'routes':['from_03'],'mature_sequences':2,'transcripts':3,'ora_tables':1,'priority_rows':2,'priority_groups':{'P1':1,'P4':1},'degradome_libraries':1,'adapter':'ACGTACGTACGT','simulation_cases':2,'alignment_checks':2},'files':[]}
  self.put('mature','>featureA\nACGT\n>featureB\nTGCA\n')
  self.put('de_summary','comparison\tretained\tpadj_NA\tup\tdown\nA_vs_B\t2\t0\t1\t1\n')
  self.put('target_summary','转录本输入：3\n')
  self.put('scientific_summary','route\tcomparison\tset\tfamily\nfrom_03\tA_vs_B\tall\tKEGG\n')
  self.put('ora_a','term\tpvalue\ntermA\t0.2\n',kind='ora_table')
  self.put('priority','comparison\tpriority_group\ttarget_expression_evidence\nA_vs_B\tP1\tNOT_ASSESSED\nA_vs_B\tP4\tNOT_ASSESSED\n')
  self.put('degradome_preprocessing','sample\tinput_reads\tclean_reads\tselected_adapter\tadapter_qc_status\tumi_extracted\tdeduplicated\nLIB_OTHER\t100\t90\tACGTACGTACGT\tPASS\tNO\tNO\n')
  self.put('degradome_summary','route\tcomparison\nfrom_03\tA_vs_B\n')
  co={'verified':True,'mapped':2,'sam_mapped':2,'mapped_candidates':5,'multimapped_suppressed':3}
  self.survey={'processing_eligible':False,'libraries':[{'sample':'LIB_OTHER','molecular_umi':'INDETERMINATE','header_umi':'NOT_DETECTED_WITHIN_TESTED_MODELS','inline_umi':'NOT_DETECTED_WITHIN_TESTED_MODELS','decision':{'status':'INDETERMINATE','confidence':'LOW','candidate_offsets':[]},'groups':[{'scan':{'rows':[{'counts':co}],'terminal_control':{'counts':dict(co)}}}]}]}
  self.put('structure',json.dumps(self.survey));self.put('structure_acceptance',json.dumps({'simulation_cases':2,'simulation_passed':True,'real_alignment_count_checks':2,'result_sha256':self.get('structure')['sha256']}))
  self.put('pdf_map','figure\tstatus\ncoverage\tNOT_AVAILABLE\n')
  self.put('mirtrace','sample\treads\tclade_informative_reads\tunexpected_clade_reads\tunexpected_clade_pct_all_input\tunexpected_clade_pct_clade_informative\nLIB_OTHER\t100\t10\t1\t1.0\t10.0\n')
  f=self.get('mature');self.c['modules']=[{'module':'example_accepted_module','source_root':str(self.data),'evidence':f['path'],'sha256':f['sha256']}]
  self.contract=self.root/'report_inputs.json';self.save()
 def tearDown(self):self.tmp.cleanup()
 def put(self,key,text,kind='table'):
  p=self.data/(key+'.txt');p.write_text(text);f={'id':key,'path':str(p),'dest':'assets/'+p.name,'sha256':r.sha(p),'bytes':p.stat().st_size,'kind':kind};self.c['files']=[x for x in self.c['files'] if x['id']!=key]+[f]
 def get(self,key):return next(x for x in self.c['files'] if x['id']==key)
 def save(self):r.dump(self.contract,self.c)
 def fail(self):
  self.save()
  with self.assertRaises((r.ContractError,OSError,KeyError)):r.build(self.root,self.contract)
 def test_real_build_html_links_and_numbers(self):
  result=r.build(self.root,self.contract);o=Path(result['report']);v=r.validate_report(o);self.assertGreater(v['local_links_verified'],10)
  s=json.loads((o/'report_summary.json').read_text());self.assertEqual(s['mature_sequences'],2);self.assertEqual(s['alignment_checks_accepted'],2);self.assertEqual(s['alignment_records_independently_verified'],2);self.assertEqual(s['coverage_pdf_missing'],1)
  text=(o/'REPORT.html').read_text();self.assertIn('AUDIT_SUMMARY',text);self.assertIn('INDETERMINATE',text);self.assertIn('AUTO不是未检测',text)
 def test_source_tamper(self):Path(self.get('mature')['path']).write_text('changed');self.fail()
 def test_missing_input(self):Path(self.get('mirtrace')['path']).unlink();self.fail()
 def test_identity(self):self.m['version']='wrong';r.dump(self.root/'config/mainline.json',self.m);self.fail()
 def test_gate(self):self.m['do_not_start']=['12_report'];r.dump(self.root/'config/mainline.json',self.m);self.fail()
 def test_frozen_tree_refused(self):self.m['status']='published';r.dump(self.root/'config/mainline.json',self.m);self.fail()
 def test_wrong_route(self):self.put('scientific_summary','route\nfrom_02\n');self.fail()
 def test_mature_count(self):self.c['expected']['mature_sequences']=3;self.fail()
 def test_priority_counts(self):self.c['expected']['priority_groups']={'P1':2};self.fail()
 def test_adapter_qc(self):f=self.get('degradome_preprocessing');self.put('degradome_preprocessing',Path(f['path']).read_text().replace('PASS','FAIL'));self.fail()
 def test_unreviewed_structure(self):self.survey['libraries'][0]['decision']['status']='DETECTED';self.put('structure',json.dumps(self.survey));self.fail()
 def test_lying_sam_count(self):self.survey['libraries'][0]['groups'][0]['scan']['terminal_control']['counts']['sam_mapped']=9;self.put('structure',json.dumps(self.survey));self.fail()
 def test_ora_count(self):self.c['expected']['ora_tables']=2;self.fail()
 def test_unsafe_destination(self):self.get('mature')['dest']='../escape.fa';self.fail()
 def test_duplicate_destination(self):self.get('mirtrace')['dest']=self.get('mature')['dest'];self.fail()
 def test_no_overwrite(self):r.build(self.root,self.contract);self.fail()
 def test_output_escape(self):
  with self.assertRaises(r.ContractError):r.build(self.root,self.contract,Path(self.tmp.name)/'outside')
 def test_broken_link(self):
  o=Path(r.build(self.root,self.contract)['report']);(o/self.get('mature')['dest']).unlink()
  with self.assertRaises(r.ContractError):r.validate_report(o)
 def test_output_hash_tamper(self):
  o=Path(r.build(self.root,self.contract)['report']);(o/'REPORT.md').write_text('modified')
  with self.assertRaises(r.ContractError):r.validate_report(o)
 def test_producer_hash_tamper(self):self.c['producer_sha256']={'config/mainline.json':'0'*64};self.fail()
 def restored_coverage(self):
  self.c['expected']['coverage_precursors']=1
  self.put('coverage_pdf','%PDF- fixture',kind='figure');f=self.get('coverage_pdf')
  self.put('pdf_map','final_name\tmirscore_id\tfigure\tstatus\texported\tsha256\nALT_ID\tOTHER_CANDIDATE\tcoverage\tEXPORTED\tcoverage_pdf.txt\t'+f['sha256']+'\n')
  self.put('coverage_acceptance',json.dumps({'status':'PASS','coverage_pdfs':1,'coordinates_and_arms_checked':2,'old_scientific_counts_modified':False}));self.save()
 def test_restored_coverage_build(self):
  self.restored_coverage();o=Path(r.build(self.root,self.contract)['report']);s=json.loads((o/'report_summary.json').read_text());self.assertEqual(s['coverage_pdf_missing'],0);self.assertEqual(s['coverage_pdf_exported'],1);self.assertIn('Coverage PDFs已恢复导出并验收',(o/'REPORT.html').read_text());self.assertNotIn('Coverage PDFs仍缺失',(o/'REPORT.html').read_text())
 def test_restored_missing_pdf_rejected(self):
  self.restored_coverage();self.c['files']=[f for f in self.c['files'] if f['id']!='coverage_pdf'];self.fail()
 def test_restored_duplicate_id_rejected(self):
  self.restored_coverage();f=self.get('pdf_map');self.put('pdf_map',Path(f['path']).read_text()+Path(f['path']).read_text().splitlines()[1]+'\n');self.fail()
 def test_restored_bad_acceptance_rejected(self):
  self.restored_coverage();self.put('coverage_acceptance',json.dumps({'status':'FAIL','coverage_pdfs':1,'coordinates_and_arms_checked':2,'old_scientific_counts_modified':False}));self.fail()
if __name__=='__main__':unittest.main()

class LineageReporting(unittest.TestCase):
 def test_absent_optional_lineage_is_pending_not_zero(self):
  self.assertEqual(r.lineage_summary({'files':[]},[]),([],None))
 def test_wrong_early_ownership_fails_closed(self):
  with tempfile.TemporaryDirectory() as d:
   d=Path(d);files=[]
   values={'lineage_evidence':{},'lineage_early_acceptance':{'status':'OLD_MIXED_AUDIT'},'lineage_impact':{},'lineage_impact_acceptance':{}}
   for k,v in values.items():
    p=d/(k+'.json');p.write_text(json.dumps(v));files.append({'id':k,'path':str(p)})
   with self.assertRaises(r.ContractError):r.lineage_summary({'files':files,'expected':{'lineage':{'libraries':1,'main_count_contribution':0}}},[])
