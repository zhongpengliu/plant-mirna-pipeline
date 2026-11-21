#!/usr/bin/env python3
"""Forward-only lineage QC; count attribution belongs to 07, never called here."""
import argparse,collections,concurrent.futures,csv,gzip,json,os,re,subprocess,sys,tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from lineage_contract import *
RAW_FIELDS=['sample','read_id','raw_sequence','raw_quality','core','clade','family','qc_prefix_candidates','core_Q20_bases','core_length','low_complexity_flag']

def scan_raw(args):
 sample,cores,variants,out,rules=args;selected=[];total=0;seen=set();ct=collections.Counter()
 for name,seq,qual in fastq(sample['raw']):
  total+=1;core=seq[:rules['core_nt']]
  if core not in cores:continue
  if name in seen:raise AuditError('duplicate selected raw ID '+sample['sample']+' '+name)
  seen.add(name);ct[core]+=1;meta=cores[core];compat=[v for v in variants[core] if seq.startswith(v)]
  selected.append(dict(zip(RAW_FIELDS,[sample['sample'],name,seq,qual,core,meta['clade'],meta['family'],';'.join(compat),sum(ord(q)-sample['phred_offset']>=rules['quality_flag_q'] for q in qual[:rules['core_nt']]),rules['core_nt'],complexity(core,rules)])))
 table(out,selected,RAW_FIELDS)
 return {'sample':sample['sample'],'raw_reads_scanned':total,'core_present_raw_reads':len(selected),'core_counts':dict(ct),'raw_records':str(out)}

def host_query(c,seqs,out):
 query={seq:'q'+str(i).zfill(6) for i,seq in enumerate(sorted(seqs))};fa=out/'host_queries.fa';fa.write_text(''.join('>'+q+'\n'+s+'\n' for s,q in query.items()));native=out/'host.bowtie'
 if query:
  cmd=[c['tools']['bowtie'],'-f','-v',str(c['rules']['host_max_mismatches']),'-k',str(c['rules']['host_loci_cap']),'--best','--strata','-p',str(c['cpus']),c['host_index'],str(fa),str(native)];run(cmd,out/'host.log');dump(out/'host_command.json',cmd)
  hits=host_hits(native,set(query.values()));log=(out/'host.log').read_text();processed=re.search(r'# reads processed:\s*(\d+)',log);mapped=re.search(r'# reads with at least one (?:reported )?alignment:\s*(\d+)',log)
  if not processed or not mapped or int(processed[1])!=len(query) or int(mapped[1])!=sum(bool(h) for h in hits.values()):raise AuditError('Bowtie1 summary/native read counts disagree')
 else:hits={};native.write_text('');(out/'host.log').write_text('No discovered unexpected queries; Bowtie not needed.\n')
 return {seq:hits[q] for seq,q in query.items()}

def evidence(root,mod,cp,c):
 verify(root,mod,cp,c,'evidence');base=result_base(mod,c);dest=base/'evidence'
 if dest.exists():raise AuditError('evidence exists; keep history, do not overwrite')
 out=Path(tempfile.mkdtemp(prefix='.evidence-',dir=str(base)));td=out/'mirtrace';cfg=out/'mirtrace_config.csv'
 with cfg.open('w') as f:
  w=csv.writer(f,lineterminator='\n')
  for s in c['samples']:w.writerow([s['raw'],s['sample'],s['adapter'],s['phred_offset']])
 cmd=[c['tools']['java'],'-Xms'+str(c['java_heap_mb'])+'m','-Xmx'+str(c['java_heap_mb'])+'m','-jar',c['tools']['mirtrace_jar'],'qc','--species',c['species'],'--protocol',c['protocol'],'--config',str(cfg),'--output-dir',str(td),'--num-threads',str(c['cpus']),'--write-fasta'];dump(out/'mirtrace_command.json',cmd);run(cmd,out/'mirtrace.log')
 report=json.loads((td/'mirtrace-results.json').read_text());samples={r['verbosename']:r for r in report['results']};original=json.loads(Path(c['existing_qc']).read_text()) if c.get('existing_qc') else None;old={r['verbosename']:r for r in original['results']} if original else None;clades=report['cladeIdentifiers'];by={};core_by_sample={};variants_by_sample={};allseq=set()
 for s in c['samples']:
  name=s['sample'];result=samples[name];st=result['stats']
  if old is not None and (st['allSeqsCount']!=old[name]['stats']['allSeqsCount'] or st['statsClades']!=old[name]['stats']['statsClades']):raise AuditError('clade reproduction differs from accepted raw QC '+name)
  filename=re.sub(r'\.(fastq|fq)(\.gz)?$','',Path(s['raw']).name)+'.fasta';found=[];cores={};variants=collections.defaultdict(list)
  for h,seq in fasta(td/'qc_passed_reads.all.collapsed'/filename):
   m=re.search(r'\bclade:(\S+)',h)
   if not m or m[1] in c['expected_clades']:continue
   n=re.match(r'seq_\d+_x(\d+)',h);family=re.search(r'\bfamily_id:(\S+)',h)
   if not n or not family or len(seq)<c['rules']['core_nt']:raise AuditError('unsupported miRTrace FASTA schema')
   core=seq[:c['rules']['core_nt']];rec={'sample':name,'qc_sequence':seq,'qc_reads':int(n[1]),'core':core,'clade':m[1],'family':family[1]};found.append(rec);allseq.update([seq,core]);variants[core].append(seq)
   if core in cores and (cores[core]['clade'],cores[core]['family'])!=(m[1],family[1]):raise AuditError('contradictory core taxonomy')
   cores[core]={'clade':m[1],'family':family[1]}
  unexpected=sum(n for k,n in zip(clades,st['statsClades']) if k not in c['expected_clades'])
  if sum(r['qc_reads'] for r in found)!=unexpected:raise AuditError('FASTA/JSON clade multiplicity mismatch '+name)
  by[name]={'raw_reads':st['allSeqsCount'],'clade_informative':sum(st['statsClades']),'unexpected_qc_reads':unexpected,'unexpected_qc_unique_sequences':len(found),'clades':dict(zip(clades,st['statsClades'])),'records':found};core_by_sample[name]=cores;variants_by_sample[name]=variants
 (out/'raw_records').mkdir();args=[(s,core_by_sample[s['sample']],variants_by_sample[s['sample']],out/'raw_records'/(s['sample']+'.tsv.gz'),c['rules']) for s in c['samples']]
 with concurrent.futures.ProcessPoolExecutor(max_workers=c['cpus']) as pool:scanned=list(pool.map(scan_raw,args))
 for scan in scanned:
  name=scan['sample'];s=by[name]
  if scan['raw_reads_scanned']!=s['raw_reads']:raise AuditError('raw scanner/tool count mismatch '+name)
  for core in core_by_sample[name]:
   if scan['core_counts'].get(core,0)<sum(r['qc_reads'] for r in s['records'] if r['core']==core):raise AuditError('raw original ID evidence does not cover QC core reads')
  scan['raw_records']='raw_records/'+name+'.tsv.gz';s['raw_link']=scan
 hits=host_query(c,allseq,out);flat=[]
 for sample,s in by.items():
  for r in s['records']:
   core=r['core'];seq=r['qc_sequence'];r.update(core_host=host_state(hits[core]),full_host=host_state(hits[seq]),core_host_hits=hits[core],full_host_hits=hits[seq],low_complexity_flag=complexity(core,c['rules']),adapter_segment_overlap=adapter_overlap(seq,next(x['adapter'] for x in c['samples'] if x['sample']==sample),c['rules']['adapter_min_exact_overlap']),origin='UNRESOLVED_CATALOG_MATCH_NOT_SPECIES_OR_CONTAMINATION_PROOF');flat.append({k:(json.dumps(v) if isinstance(v,(list,dict)) else v) for k,v in r.items()})
  s['host_compatible_full_qc_reads']=sum(r['qc_reads'] for r in s['records'] if r['full_host'].startswith(('EXACT','ONE_MISMATCH')));s['host_compatible_core_qc_reads']=sum(r['qc_reads'] for r in s['records'] if r['core_host'].startswith(('EXACT','ONE_MISMATCH')))
 table(out/'sequence_evidence.tsv',flat,['sample','qc_sequence','qc_reads','core','clade','family','core_host','full_host','core_host_hits','full_host_hits','low_complexity_flag','adapter_segment_overlap','origin']);dump(out/'evidence.json',{'job':os.environ['SLURM_JOB_ID'],'phase':'01c_evidence','libraries':by,'posterior_status':'NOT_ASSESSED_IN_EARLY_PHASE','rules':c['rules'],'quality_metadata_correction':'miRTrace minPhredScore=0 is MIN_PHRED_REPORTED (histogram axis). Actual v1.0.1 rejects reads with >50% bases below Q20. It does not mean quality filtering was disabled.','scope':'Auto-discovered non-expected clade cores; raw read IDs are all first20-core matches, a conservative superset of QC-passed collapsed variants; no reads filtered.'})
 verify(root,mod,cp,c,'evidence',full=False);out.rename(dest);print('EVIDENCE_ACCEPTED '+str(dest),flush=True)

def main():
 p=argparse.ArgumentParser();p.add_argument('command',choices=['preflight','evidence','accept']);p.add_argument('--root',type=Path,required=True);a=p.parse_args();root,mod,cp,c=context(a.root);base=result_base(mod,c)
 if a.command=='preflight':
  seal(root,mod,cp,c,'evidence');dump(base/'preflight.json',{'status':'PASS','job':os.environ['SLURM_JOB_ID'],'downstream_inputs_accessed':False});return
 if a.command=='evidence':evidence(root,mod,cp,c)
 if a.command in ('evidence','accept'):
  verify(root,mod,cp,c,'evidence',full=True);ev=json.loads((base/'evidence/evidence.json').read_text());summary=[]
  for name,e in ev['libraries'].items():
   summary.append({'sample':name,'raw_reads':e['raw_reads'],'unexpected_qc_reads':e['unexpected_qc_reads'],'clade_informative_reads':e['clade_informative'],'unexpected_pct_all':100*e['unexpected_qc_reads']/e['raw_reads'],'unexpected_pct_informative':100*e['unexpected_qc_reads']/e['clade_informative'] if e['clade_informative'] else None,'core_host_compatible_qc_reads':e['host_compatible_core_qc_reads'],'full_host_compatible_qc_reads':e['host_compatible_full_qc_reads'],'impact':'NOT_ASSESSED_EARLY_QC_ONLY'})
  table(base/'library_summary.tsv',summary);dump(base/'acceptance.json',{'status':'FORWARD_QC_ACCEPTED_ADVISORY_ONLY','job':os.environ['SLURM_JOB_ID'],'libraries':len(summary),'all_inputs_sha256_reverified':True,'downstream_inputs_accessed':False,'filtering':False})
  dump(base/'output_manifest.json',{str(p.relative_to(base)):sha(p) for p in base.rglob('*') if p.is_file() and p.name!='output_manifest.json'})
if __name__=='__main__':main()
