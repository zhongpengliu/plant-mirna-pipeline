#!/usr/bin/env python3
"""07-owned posterior diagnostic: consumes early evidence; never calls 01c."""
import argparse,collections,concurrent.futures,csv,gzip,json,os,re,sys,tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from lineage_contract import *
def scan_clean(args):
 sample,raw_path,out=args;raw={r['read_id']:r for r in rows(raw_path)};selected=[];seen=set();total=0
 for name,seq,qual in fastq(sample['clean']):
  total+=1
  if name not in raw:continue
  if name in seen:raise AuditError('duplicate linked clean ID '+name)
  seen.add(name);r=raw[name];relation,positions=trim_relation(r['raw_sequence'],seq)
  selected.append({'sample':sample['sample'],'read_id':name,'raw_sequence':r['raw_sequence'],'raw_core':r['core'],'clean_sequence':seq,'clean_quality':qual,'relation':relation,'trim5_possible_positions':positions,'core_retained':seq.startswith(r['core'])})
 fields=['sample','read_id','raw_sequence','raw_core','clean_sequence','clean_quality','relation','trim5_possible_positions','core_retained'];table(out,selected,fields)
 return {'sample':sample['sample'],'clean_reads_scanned':total,'linked_clean_reads':len(selected),'not_found_in_clean':len(raw)-len(selected),'diverged_or_reverse_records':sum(r['relation']!='EXACT_SUBSTRING' for r in selected),'path':str(out)}

def index_unique(rs,key):
 d={}
 for r in rs:
  k=key(r)
  if k in d:raise AuditError('duplicate accepted count identity')
  d[k]=r
 return d

def impact(root,mod,cp,c):
 base=result_base(mod,c);dest=base/'impact'
 if dest.exists():raise AuditError('impact exists; refuse overwrite')
 ev=json.loads(Path(c['evidence']['json']).read_text())
 ea=json.loads(Path(c['evidence']['acceptance']).read_text())
 if ea['status']!='FORWARD_QC_ACCEPTED_ADVISORY_ONLY' or ea['downstream_inputs_accessed'] or ea['filtering'] or ea['job']!=ev['job']:raise AuditError('early QC acceptance/identity mismatch')
 if set(ev['libraries'])!={x['sample'] for x in c['samples']}:raise AuditError('early/posterior sample identity mismatch')
 if not posterior_ready(c.get('posterior')):
  dest.mkdir();dump(dest/'impact.json',{'status':'PENDING_07_NOT_AVAILABLE','main_count_contribution':None,'reason':'early 01c has no dependency on 07; never substitute zero for missing downstream evidence'});return
 if not (base/'sealed_posterior.json').exists():seal(root,mod,cp,c,'posterior')
 verify(root,mod,cp,c,'posterior');files=c['posterior']['files'];out=Path(tempfile.mkdtemp(prefix='.impact-',dir=str(base)));(out/'clean_records').mkdir();known={s['sample']:s for s in rows(files['read_statistics'])};clean_stats={Path(s['file']).name:s for s in rows(files['clean_statistics'])}
 args=[(s,Path(c['evidence']['raw_records'][s['sample']]),out/'clean_records'/(s['sample']+'.tsv.gz')) for s in c['samples']]
 with concurrent.futures.ProcessPoolExecutor(max_workers=c['cpus']) as pool:scanned=list(pool.map(scan_clean,args))
 linked={};summaries={}
 for s,scan in zip(c['samples'],scanned):
  name=s['sample'];expected=int(clean_stats[Path(s['clean']).name]['num_seqs'])
  if scan['clean_reads_scanned']!=expected:raise AuditError('clean count mismatch')
  if scan['diverged_or_reverse_records']:raise AuditError('unexpected clean transformation; do not infer no impact')
  linked[name]=rows(scan['path']);scan['path']='clean_records/'+name+'.tsv.gz';summaries[name]=scan
 features=index_unique(rows(files['features']),lambda r:r['mature_id']);counts=index_unique(rows(files['counts']),lambda r:r['mature_id']);main=index_unique(rows(files['main_features']),lambda r:r['mature_id']);precursors=dict(fasta(files['precursors']));reps=rows(files['representatives']);arms=rows(files['arms'])
 if len(main)!=c['posterior']['expected_main_sequences'] or len(reps)!=c['posterior']['expected_precursors'] or set(precursors)!={r['final_name'] for r in reps}:raise AuditError('main/precursor identity contract mismatch')
 for r in reps:
  if precursors[r['final_name']]!=r['submitted_seq'].upper().replace('U','T'):raise AuditError('181 precursor sequence identity mismatch')
 for k,r in main.items():
  if k not in features or r['sequence']!=features[k]['sequence']:raise AuditError('main vs 07 feature sequence mismatch')
 assigned=index_unique(rows(files['assigned']),lambda r:(r['sample'],r['read_seq']));ambiguous=index_unique(rows(files['ambiguous']),lambda r:(r['sample'],r['read_seq']))
 if set(assigned)&set(ambiguous):raise AuditError('assigned and ambiguous overlap')
 targets={s:set(r['clean_sequence'] for r in v) for s,v in linked.items()};codes={r['code']:r['sample'] for r in known.values()};seen07={};all_input_totals=collections.Counter()
 for h,seq in fasta(files['all_reads']):
  m=re.fullmatch(r'([A-Z0-9]+)_\d+_x([1-9]\d*)',h)
  if not m or m[1] not in codes:raise AuditError('07 collapsed FASTA identity schema mismatch')
  name=codes[m[1]];n=int(m[2]);all_input_totals[name]+=n
  if seq in targets[name]:
   key=(name,seq)
   if key in seen07:raise AuditError('duplicate collapsed clean sequence')
   seen07[key]=n
 for name,n in all_input_totals.items():
  if n!=int(known[name]['usable_reads']):raise AuditError('07 collapsed abundance does not match accepted statistics')
 details=[]
 for name,recs in linked.items():
  cc=collections.Counter(r['clean_sequence'] for r in recs);at,ds=attribution(name,cc,assigned,ambiguous,seen07,set(main),counts)
  for r in ds:
   seq=r['clean_sequence'];r['forward_precursor_exact_ids']=';'.join(k for k,v in precursors.items() if seq in v);r['reverse_precursor_exact_ids']=';'.join(k for k,v in precursors.items() if rc(seq) in v)
   if r['assignment'].startswith('ASSIGNED'):
    matching=[a for a in arms if a['mature_id']==r['feature_id'] and seq in precursors[a['precursor_id']][int(a['window_start0']):int(a['window_end0'])]]
    if not matching:raise AuditError('assigned linkage not supported by accepted 07 arm window')
   details.append(r)
  summaries[name].update(assignment_counts=at,main_count_contribution=at.get('ASSIGNED_MAIN',0),impact='DIRECT_MAIN_CONTRIBUTION_DETECTED_ORIGIN_UNRESOLVED' if at.get('ASSIGNED_MAIN',0) else 'NO_DIRECT_MAIN_CONTRIBUTION_WITHIN_DISCOVERED_CORE_SCOPE')
 table(out/'count_impact.tsv',details,['sample','clean_sequence','linked_original_reads','assignment','feature_id','accepted_sequence_abundance','forward_precursor_exact_ids','reverse_precursor_exact_ids']);total=sum(x['main_count_contribution'] for x in summaries.values());dump(out/'impact.json',{'status':'ASSESSED','job':os.environ['SLURM_JOB_ID'],'libraries':summaries,'main_count_contribution':total,'count_or_DE_recomputation_performed':False,'future_recompute_review_required':bool(total),'scope':'Original read-ID linked, discovered unexpected cores only; not proof of absence of all exogenous reads. No deletion/filtering; no 08/ORA recomputation.'});verify(root,mod,cp,c,'posterior',full=False);out.rename(dest);print('IMPACT_ACCEPTED '+str(dest),flush=True)

def finish(root,mod,cp,c):
 base=result_base(mod,c);ev=json.loads(Path(c['evidence']['json']).read_text());p=json.loads((base/'impact/impact.json').read_text());summary=[]
 for name,e in ev['libraries'].items():
  v=p.get('libraries',{}).get(name,{});summary.append({'sample':name,'unexpected_qc_reads':e['unexpected_qc_reads'],'raw_ID_core_matches':e['raw_link']['core_present_raw_reads'],'clean_linked_reads':v.get('linked_clean_reads'),'main_count_contribution':v.get('main_count_contribution'),'impact':v.get('impact','PENDING_07_NOT_AVAILABLE')})
 if c.get('previous_impact') and p['status']=='ASSESSED':
  previous=json.loads(Path(c['previous_impact']).read_text())
  for name,v in p['libraries'].items():
   for key in ['linked_clean_reads','not_found_in_clean','diverged_or_reverse_records','assignment_counts','main_count_contribution']:
    if v[key]!=previous['libraries'][name][key]:raise AuditError('posterior refactor changed accepted diagnostic '+name+' '+key)
 table(base/'library_summary.tsv',summary)
 dump(base/'acceptance.json',{'status':p['status'],'job':os.environ['SLURM_JOB_ID'],'owner':'07_quantification','no_reverse_call_to_01c':True,'main_count_contribution':p.get('main_count_contribution'),'all_inputs_sha256_reverified':True,'filtering_or_count_recomputation':False})
 dump(base/'output_manifest.json',{str(p.relative_to(base)):sha(p) for p in base.rglob('*') if p.is_file() and p.name!='output_manifest.json'})
def main():
 p=argparse.ArgumentParser();p.add_argument('command',choices=['preflight','impact','accept']);p.add_argument('--root',type=Path,required=True);a=p.parse_args();root,mod,cp,c=context(a.root,'07_quantification');base=result_base(mod,c)
 if a.command=='preflight':
  # Evidence is an input artifact, not a backwards execution dependency.
  base.mkdir(parents=True,exist_ok=True)
  if posterior_ready(c.get('posterior')):seal(root,mod,cp,c,'posterior')
  return
 if a.command=='impact':impact(root,mod,cp,c)
 if c.get('posterior') is not None:verify(root,mod,cp,c,'posterior',full=True)
 finish(root,mod,cp,c)
if __name__=='__main__':main()
