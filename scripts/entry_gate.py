#!/usr/bin/env python3
"""One identity and allocation gate; no scientific execution or filtering."""
import argparse,json,os,shlex,sys
from pathlib import Path
from run_config import parse_sbatch_resources

def gate(root,name,mode,environ):
 c=json.loads((root/'config/mainline.json').read_text());spec=c['modules'].get(name)
 if spec is None or root.name!=c['version'] or Path(c['tree']).resolve()!=root:raise ValueError('version/module identity mismatch')
 if mode=='--list':return {}
 if c['status']!='release_candidate':raise ValueError('Frozen published tree is read-only; create/configure a new candidate before computing')
 if not environ.get('SLURM_JOB_ID'):raise ValueError('Computing requires the standard Slurm entry, never login-node execution')
 if name in c.get('do_not_start',[]):raise ValueError('Module not authorized by mainline contract')
 diagnostic=(name=='01c_mirtrace' and mode in ['--lineage-preflight','--lineage-evidence','--lineage-accept']) or (name=='07_quantification' and mode in ['--lineage-preflight','--lineage-impact','--lineage-accept'])
 if spec['role'].startswith('accepted_readonly') and not diagnostic:raise ValueError('This project reuses accepted results read-only; no authorized biological rerun')
 cpus,mem=parse_sbatch_resources(root/'modules'/name/'run.slurm')
 return {'MIRNA_RUN_ROOT':str(root),'MIRNA_RUN_THREADS':str(cpus),'MIRNA_RUN_MEMORY_GB':str(mem)}
def main():
 p=argparse.ArgumentParser();p.add_argument('--module-dir',type=Path,required=True);p.add_argument('--mode',default='');a=p.parse_args();d=a.module_dir.resolve();r=d.parents[1]
 try:
  for k,v in gate(r,d.name,a.mode,os.environ).items():print('export '+k+'='+shlex.quote(v))
 except (ValueError,KeyError,OSError) as e:print('ENTRY GATE: '+str(e),file=sys.stderr);return 2
 return 0
if __name__=='__main__':sys.exit(main())
