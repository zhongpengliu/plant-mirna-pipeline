import ast,json,os,sys,tempfile,unittest
from pathlib import Path
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'scripts'))
from entry_gate import gate
from mainline import data_root
class ForwardRelease(unittest.TestCase):
 def test_no_reverse_dependency_or_early_posterior_configuration(self):
  c=json.loads((R/'modules/01c_mirtrace/config/lineage_inputs.json').read_text());self.assertNotIn('posterior',c);self.assertTrue(all('clean' not in x for x in c['samples']))
  s=(R/'modules/01c_mirtrace/lib/lineage_audit.py').read_text();t=ast.parse(s);self.assertFalse({'impact','scan_clean'} & {n.name for n in t.body if isinstance(n,ast.FunctionDef)});self.assertNotIn('lineage_impact',s)
  p=(R/'modules/07_quantification/lib/lineage_impact.py').read_text();self.assertNotIn('from lineage_audit',p);self.assertNotIn('subprocess.run',p)
 def test_forward_order(self):
  c=json.loads((R/'config/mainline.json').read_text());o=c['workflow_order'];self.assertEqual(len(o),len(set(o)));self.assertLess(o.index('01c_mirtrace'),o.index('02_trim_clean'));self.assertLess(o.index('02_trim_clean'),o.index('07_quantification'));self.assertLess(o.index('07_quantification'),o.index('12_report'))
 def test_all_standard_entries_use_shared_gate_and_resources(self):
  for p in (R/'modules').glob('*/run.slurm'):
   self.assertIn('entry_guard.sh',p.read_text());self.assertIn('#SBATCH --cpus-per-task=',p.read_text());self.assertIn('#SBATCH --mem=',p.read_text())
 def test_published_data_root_is_not_10_root(self):
  c={'formal_published_current':'/formal','accepted_10_tree':'/accepted10','upstream_accepted_root':'/upstream'};self.assertEqual(data_root(c,{'data_root':'published'}),Path('/formal'));self.assertEqual(data_root(c,{'data_root':'published','source_tree':'/accepted11'}),Path('/accepted11'));self.assertEqual(data_root(c,{'data_root':'accepted_10_tree'}),Path('/accepted10'))
 def test_entry_gates_fail_closed_and_keep_list_readonly(self):
  with tempfile.TemporaryDirectory() as d:
   r=Path(d)/'v9.9.9';(r/'config').mkdir(parents=True);(r/'modules/07_quantification').mkdir(parents=True)
   (r/'modules/07_quantification/run.slurm').write_text('#SBATCH --cpus-per-task=2\n#SBATCH --mem=4G\n');c={'version':r.name,'tree':str(r),'status':'published','modules':{'07_quantification':{'role':'accepted_readonly'}}};p=r/'config/mainline.json';p.write_text(json.dumps(c))
   with self.assertRaisesRegex(ValueError,'Frozen'):gate(r,'07_quantification','--lineage-impact',{'SLURM_JOB_ID':'1'})
   self.assertEqual(gate(r,'07_quantification','--list',{}),{})
   c['status']='release_candidate';p.write_text(json.dumps(c))
   with self.assertRaisesRegex(ValueError,'Slurm'):gate(r,'07_quantification','--lineage-impact',{})
   self.assertEqual(gate(r,'07_quantification','--lineage-impact',{'SLURM_JOB_ID':'1'})['MIRNA_RUN_THREADS'],'2')
   with self.assertRaisesRegex(ValueError,'read-only'):gate(r,'07_quantification','',{'SLURM_JOB_ID':'1'})
 def test_submit_creates_slurm_log_directories_before_sbatch(self):
  from workflow import slurm_submit_args, slurm_submit_spec
  with tempfile.TemporaryDirectory() as d:
   root=Path(d)/'v9.9.9'
   (root/'scripts').mkdir(parents=True)
   (root/'modules/12_report').mkdir(parents=True)
   (root/'scripts/release_review.slurm').write_text('#SBATCH --output=logs/release_review.%j.out\n')
   (root/'modules/12_report/run.slurm').write_text('#SBATCH --output=logs/%x.%j.out\n')
   args, cwd=slurm_submit_spec(root,'review',slurm_sbatch='/bin/echo')
   self.assertTrue((root/'logs').is_dir())
   self.assertEqual(cwd, root)
   self.assertEqual(args[1],'--chdir='+str(root))
   self.assertFalse((root/'modules/12_report/logs').exists())
   args, cwd=slurm_submit_spec(root,'submit','12_report',slurm_sbatch='/bin/echo')
   self.assertTrue((root/'modules/12_report/logs').is_dir())
   self.assertEqual(cwd, root/'modules/12_report')
   self.assertEqual(args[1],'--chdir='+str(root/'modules/12_report'))
   self.assertEqual(args[-1],str(root/'modules/12_report/run.slurm'))
   args=slurm_submit_args(root,'submit','12_report','--list',slurm_sbatch='/bin/true')
   self.assertEqual(args[-1],'--list')
