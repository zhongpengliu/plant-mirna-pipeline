#!/usr/bin/env python3
"""Release regression validation only. Synthetic fixtures never copy real results."""
import argparse,ast,datetime,json,os,re,subprocess,sys
from pathlib import Path

def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);a=p.parse_args();r=a.root.resolve();c=json.loads((r/'config/mainline.json').read_text());cfg=json.loads((r/'config/release_review.json').read_text())
 assert c['status']=='release_candidate' and c['tree']==str(r) and c['version']==r.name
 assert os.environ.get('SLURM_JOB_ID') and int(os.environ['SLURM_CPUS_PER_TASK'])==cfg['resources']['cpus'] and int(os.environ['SLURM_MEM_PER_NODE'])==1024*cfg['resources']['memory_gib']
 out=r/'docs/final_review'/('job_'+os.environ['SLURM_JOB_ID']);out.mkdir(parents=True,exist_ok=False)
 env={k:v for k,v in os.environ.items() if not k.startswith(('SLURM_','MIRNA_RUN_'))};env['PATH']=str(Path(sys.executable).parent)+os.pathsep+env.get('PATH','');env['PYTHONDONTWRITEBYTECODE']='1';env['TMPDIR']=str(r.parents[1]/'work/release-tests'/r.name/os.environ['SLURM_JOB_ID']);Path(env['TMPDIR']).mkdir(parents=True,exist_ok=True)
 env['MIRNA_TEST_QC_BIN']=cfg['optional_qc_bin'];env['LINEAGE_TEST_CONFIG']=cfg['lineage_test_config']
 commands=[]
 def run(cmd,name):
  q=subprocess.run(list(map(str,cmd)),cwd=r,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True);(out/(name+'.log')).write_text(q.stdout);commands.append({'name':name,'command':list(map(str,cmd)),'exit_code':q.returncode,'pytest_summary':q.stdout.splitlines()[-1:]});print(name,q.returncode,q.stdout[-1600:],flush=True);return q.returncode
 for q in sorted(r.rglob('*.py')):
  if not set(q.relative_to(r).parts)&{'archive','work','results','results_unified_structure','results_scientific','logs','.pixi','references','docs'}:ast.parse(q.read_text(),filename=str(q))
 shell=[]
 for q in sorted(r.rglob('*')):
  if q.is_symlink() or not q.is_file() or set(q.relative_to(r).parts)&{'archive','work','results','results_unified_structure','results_scientific','logs','.pixi','references','docs'}:continue
  if q.suffix in ('.sh','.slurm'):
   z=subprocess.run(['bash','-n',str(q)],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True);shell.append({'path':str(q.relative_to(r)),'returncode':z.returncode,'error':z.stdout})
 (out/'shell_syntax.json').write_text(json.dumps(shell,indent=2));failed=any(x['returncode'] for x in shell)
 failed=bool(run([sys.executable,'scripts/mainline.py','check'],'mainline')) or failed
 dirs=[r/'tests']+sorted((r/'modules').glob('*/tests'))
 for d in dirs:
  # Each suite in a separate process avoids duplicate test_current_inputs module namespaces.
  failed=bool(run([sys.executable,'-m','pytest','-q','--import-mode=importlib',str(d),'-o','cache_dir='+str(r/'work/pytest-cache'),'--basetemp='+str(Path(env['TMPDIR'])/d.parent.name)],str(d.relative_to(r)).replace('/','_'))) or failed
 v={'status':'FAIL' if failed else 'PASS','job':os.environ['SLURM_JOB_ID'],'resources':cfg['resources'],'commands':commands,'shell_scripts_checked':len(shell),'source_scope':'standard 01-12 source and regression fixtures; not end-to-end biological rerun','time_Asia_Shanghai':datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat()};(out/'review.json').write_text(json.dumps(v,ensure_ascii=False,indent=2)+'\n');return int(failed)
if __name__=='__main__':sys.exit(main())
