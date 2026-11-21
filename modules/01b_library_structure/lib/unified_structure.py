#!/usr/bin/env python3
"""Uniform read-only structure study. Simulation gate precedes all real-data access."""
import sys,json,hashlib,os,subprocess,datetime
from pathlib import Path
from collections import Counter
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE));sys.path.insert(0,str(HERE.parent/'tests'))
from survey_io import verify_pinned_file,stratified_sample
from survey_models import trim_adapter,header_umi_evidence,inline_umi_after_adapter
from unified_alignment import scan_queries
from unified_rules import decide,aggregate
from simulate_unified_structure import simulate

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def verify_lock(lockfile):
    lock=json.loads(Path(lockfile).read_text())
    for p,h in lock['files'].items():
        if sha(p)!=h:raise RuntimeError('Prerequisite source/rule hash drift: '+p)
    return lock

def analyze(records,adapter,index,rules,threads):
    ins=[trim_adapter(s,adapter)[0] for _,s in records]
    scan=scan_queries(ins,index,rules,threads)
    return dict(scan=scan,decision=decide(scan,rules))

def real_study(cfg,rules,outdir,threads,index):
    for spec in cfg['files'].values():verify_pinned_file(spec)
    for spec in cfg.get('metadata',{}).get('sources',[]):verify_pinned_file(spec)
    libs=[]
    adapter=cfg['known_adapter_3p']
    for sample in cfg['samples']:
        name=sample['name'];spec=cfg['files'][name]
        strata,windows=stratified_sample(spec['path'],sample['total_reads'],rules['reads_per_window'],tuple(rules['windows']))
        groups=[];observations=[]
        for window,recs in strata.items():
            lens=Counter(len(s) for _,s in recs)
            header=header_umi_evidence([h for h,_ in recs])
            inline=inline_umi_after_adapter([s for _,s in recs],cfg['adapter_catalog'])
            observations.append(dict(window=window,n=len(recs),raw_lengths=dict(lens),header_umi=header,inline_after_adapter=inline))
            all_recs=[('ALL',recs)]
            # All lengths meeting same pre-specified minimum, even if they duplicate ALL.
            for L,n in sorted(lens.items()):
                if n>=rules['min_group_reads'] and n/len(recs)>=rules['min_group_fraction']:
                    all_recs.append(('length_'+str(L),[(h,s) for h,s in recs if len(s)==L]))
            for label,part in all_recs:
                print('GROUP',name,window,label,len(part),flush=True)
                result=analyze(part,adapter,index,rules,threads)
                groups.append(dict(group=window+':'+label,**result))
                # Incremental per-group checkpoint, never accepted analysis data.
                checkpoint=Path(outdir)/('checkpoint_'+name+'.json')
                checkpoint.write_text(json.dumps(dict(sample=name,observations=observations,groups=groups),indent=2)+'\n')
        summary=aggregate(groups)
        lib=dict(sample=name,input=spec,windows=windows,observations=observations,groups=groups,decision=summary,
                 header_umi='NOT_DETECTED_WITHIN_TESTED_MODELS' if all(o['header_umi']['header_umi_fraction']==0 for o in observations) else 'REVIEW_PATTERNS',
                 header_scope_confidence='HIGH_FOR_TESTED_HEADER_PATTERNS_ONLY',
                 inline_umi='NOT_DETECTED_WITHIN_TESTED_MODELS' if not any(o['inline_after_adapter']['passed'] for o in observations) else 'SUFFIX_PATTERN_REQUIRES_PROTOCOL',
                 adapter_3p=dict(sequence=adapter,status='ACCEPTED_IDENTIFICATION_PRESERVED'),
                 molecular_umi='INDETERMINATE',quality_error_vs_technical='INDETERMINATE: base qualities not diagnostic proof; no protocol-specific correction applied')
        libs.append(lib)
    return dict(library_kind='degradome',libraries=libs,must_recompute=False,processing_eligible=False,
                reason='Read-only evidence study; no confirmed technical processing contract. No automatic UMI deduplication.',
                ORA_09_rerun=False,report12_run=False,
                generated_at=datetime.datetime.now().astimezone().isoformat())

def main():
    import argparse
    a=argparse.ArgumentParser();a.add_argument('--config',required=True);a.add_argument('--rules',required=True);a.add_argument('--lock',required=True);a.add_argument('--outdir',required=True);a.add_argument('--index',required=True);a.add_argument('--threads',type=int,default=4);args=a.parse_args()
    if not os.environ.get('SLURM_JOB_ID'):raise RuntimeError('Real/simulation alignment study requires Slurm allocation')
    out=Path(args.outdir)
    if out.exists():raise RuntimeError('Output exists; archive prior failure explicitly before retry')
    out.mkdir(parents=True)
    lock=verify_lock(args.lock);rules=json.loads(Path(args.rules).read_text())
    sim=simulate(out/'simulations',rules,args.threads)
    (out/'SIMULATION_GATE_PASSED.json').write_text(json.dumps(dict(passed=True,report_sha256=sha(out/'simulations/simulation_results.json'),lock_sha256=sha(args.lock)),indent=2)+'\n')
    # No FASTQ or reference input for real study is opened until the simulation gate passes.
    verify_lock(args.lock)
    cfg=json.loads(Path(args.config).read_text())
    result=real_study(cfg,rules,out,args.threads,args.index)
    verify_lock(args.lock)
    result['preregistration_sha256']=sha(args.lock);result['simulation_report_sha256']=sha(out/'simulations/simulation_results.json')
    (out/'unified_structure.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
    rows=['sample\tgroup\tstatus\tconfidence\toffsets\treason']
    for lib in result['libraries']:
        for g in lib['groups']:
            d=g['decision'];rows.append('\t'.join([lib['sample'],g['group'],d['status'],d['confidence'],str(d['candidate_offsets']),d['reason']]))
    (out/'group_summary.tsv').write_text('\n'.join(rows)+'\n')
    manifest={str(p.relative_to(out)):sha(p) for p in out.rglob('*') if p.is_file()}
    (out/'output_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    (out/'complete.done').write_text(result['generated_at']+'\n')
    print('UNIFIED_STUDY_COMPLETE no processing / no recomputation',flush=True)

if __name__=='__main__':main()
