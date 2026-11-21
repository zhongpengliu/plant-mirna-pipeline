#!/usr/bin/env python3
"""Sole user dispatcher: inspect, plan, submit ONE explicitly named standard stage."""
import argparse,json,os,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]

def slurm_submit_spec(root, command, module=None, mode='', slurm_sbatch='sbatch'):
    """Create #SBATCH --output directories, then return (args, cwd).

    This cluster sets SLURM_SUBMIT_DIR to the directory where sbatch is invoked,
    not the --chdir path. Standard entries resolve scripts as $SLURM_SUBMIT_DIR/../../scripts,
    so sbatch must be started in the module directory (or the tree root for review).
    """
    if command=='review':
        (root/'logs').mkdir(parents=True, exist_ok=True)
        return [slurm_sbatch, '--chdir='+str(root), str(root/'scripts/release_review.slurm')], root
    d=root/'modules'/module
    (d/'logs').mkdir(parents=True, exist_ok=True)
    args=[slurm_sbatch, '--chdir='+str(d), str(d/'run.slurm')]
    if mode:
        args.append(mode)
    return args, d

def slurm_submit_args(root, command, module=None, mode='', slurm_sbatch='sbatch'):
    return slurm_submit_spec(root, command, module, mode, slurm_sbatch)[0]

def slurm_submit(root, command, module=None, mode='', slurm_sbatch='sbatch'):
    args, cwd = slurm_submit_spec(root, command, module, mode, slurm_sbatch)
    env=os.environ.copy()
    if command=='submit':
        env['MIRNA_MODULE_DIR']=str(cwd)
    return subprocess.call(args, cwd=str(cwd), env=env)

def main():
    p=argparse.ArgumentParser();p.add_argument('command',choices=['check','plan','submit','review']);p.add_argument('module',nargs='?');p.add_argument('mode',nargs='?',default='');a=p.parse_args();c=json.loads((ROOT/'config/mainline.json').read_text())
    if a.command=='check':return subprocess.call([sys.executable,str(ROOT/'scripts/mainline.py'),'check'])
    if a.command=='plan':
        for i,name in enumerate(c['workflow_order'],1):print('%02d %s %s %s'%(i,name,c['modules'][name]['role'],c['modules'][name].get('data','')))
        print('03b由05调用；01c仅前向QC；07可消费01c证据，不回调；不是端到端本版重跑。');return 0
    if c['status']!='release_candidate':p.error('Frozen release is read-only: configure a real new candidate for computation; check/plan remain available')
    if a.command=='review':
        return slurm_submit(ROOT,'review',slurm_sbatch=c.get('slurm_sbatch','sbatch'))
    if a.module not in c['modules']:p.error('unknown standard module')
    if a.module in c.get('do_not_start',[]):p.error('module is not authorized')
    if a.module=='03b_contamination':p.error('03b is an existing 05 substep, not independently scheduled')
    return slurm_submit(ROOT,'submit',a.module,a.mode,c.get('slurm_sbatch','sbatch'))

if __name__=='__main__':
    sys.exit(main())
