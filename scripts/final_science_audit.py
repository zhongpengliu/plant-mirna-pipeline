#!/usr/bin/env python3
"""Read-only final checks of immutable source/science/report identities."""
import argparse,csv,hashlib,importlib.util,json,os,sys,tarfile
from pathlib import Path

def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def manifest_check(root,mp,expected=None):
 if expected and sha(mp)!=expected:raise ValueError('baseline manifest identity mismatch: '+str(mp))
 m=json.loads(Path(mp).read_text())
 for rel,x in m.items():
  h=x['sha256'] if isinstance(x,dict) else x
  if sha(root/rel)!=h:raise ValueError('protected data/source changed '+str(root/rel))
 return len(m)
def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();r=a.root.resolve();cfg=json.loads((r/'config/final_audit.json').read_text());m=json.loads((r/'config/mainline.json').read_text());assert m['version']==r.name and m['tree']==str(r)
 checked={}
 for x in cfg['protected_source_trees']:checked[x['root']]=manifest_check(Path(x['root']),Path(x['manifest']),x.get('sha256'))
 for x in cfg.get('protected_source_archives',[]):
  root=Path(x['root']);archive=Path(x['archive']);assert sha(archive)==x['sha256'];n=0
  with tarfile.open(archive) as tf:
   for member in tf:
    if not member.isfile():continue
    rel=Path(member.name).relative_to(root.name)
    if '..' in rel.parts:raise ValueError('unsafe historical archive member')
    assert hashlib.sha256(tf.extractfile(member).read()).hexdigest()==sha(root/rel),str(root/rel);n+=1
  checked[str(root)]=n
 for x in cfg['protected_data_manifests']:checked[x['root']]=manifest_check(Path(x['root']),Path(x['manifest']),x['sha256'])
 cp=r/'modules/12_report/config/report_inputs.json';c=json.loads(cp.read_text())
 for f in c['files']:
  if sha(f['path'])!=f['sha256'] or Path(f['path']).stat().st_size!=f['bytes']:raise ValueError('accepted input changed: '+f['id'])
 mod=r/'modules/12_report/lib/collect.py';sp=importlib.util.spec_from_file_location('report_final',mod);co=importlib.util.module_from_spec(sp);sp.loader.exec_module(co)
 summary=co.summarize(c);validation=co.validate_report(r/'modules/12_report/results/report');assert summary['mature_sequences']==cfg['expected_main_sequences'] and summary['coverage_pdf_exported']==cfg['expected_precursors'] and summary['coverage_pdf_missing']==0 and summary['ora_tables']==cfg['expected_ora_tables'] and summary['lineage_main_contribution']==0
 by={x['id']:Path(x['path']) for x in c['files']};lines=by['mature'].read_text().splitlines();ids=[l[1:].split()[0] for l in lines if l.startswith('>')];sequences=[];seq=[]
 for l in lines:
  if l.startswith('>'):
   if seq:sequences.append(''.join(seq));seq=[]
  else:seq.append(l.strip())
 if seq:sequences.append(''.join(seq))
 assert len(ids)==len(set(ids))==len(sequences)==len(set(sequences))==cfg['expected_main_sequences']
 with by['pdf_map'].open() as f:pdf=list(csv.DictReader(f,delimiter='\t'))
 groups={k:{x['final_name'] for x in pdf if x['figure']==k and x['status']=='EXPORTED'} for k in ['coverage','structure']};assert groups['coverage']==groups['structure'] and len(groups['coverage'])==cfg['expected_precursors']
 post=json.loads(by['lineage_impact'].read_text());old=json.loads(Path(cfg['historical_impact']).read_text())
 for name,new in post['libraries'].items():
  for key in ['linked_clean_reads','not_found_in_clean','diverged_or_reverse_records','assignment_counts','main_count_contribution']:assert new[key]==old['libraries'][name][key],(name,key)
 with by['lineage_count_impact'].open() as f:count_rows=list(csv.DictReader(f,delimiter='\t'))
 assert not any(x['forward_precursor_exact_ids'] or x['reverse_precursor_exact_ids'] for x in count_rows)
 result={'status':'PASS','job':os.environ.get('SLURM_JOB_ID'),'protected_manifests_checked':checked,'fixed_report_inputs_checked':len(c['files']),'main_sequences_unique':len(ids),'coverage_pdfs':len(groups['coverage']),'structure_pdfs':len(groups['structure']),'ora_tables':summary['ora_tables'],'priority_rows':summary['priority_rows'],'lineage_impact_total':summary['lineage_main_contribution'],'lineage_old_new_impact_identical':True,'report_validation':validation,'science_recomputation':False,'no_filtering':True,'scope':'source contracts/regressions, immutable input/output identities and report; no claim of a new biological end-to-end rerun'};a.output.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n');print(json.dumps(result,ensure_ascii=False))
if __name__=='__main__':main()
