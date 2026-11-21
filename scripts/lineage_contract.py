"""Shared input/identity and sequence contracts. No filtering or taxonomy inference."""
import collections,csv,gzip,hashlib,json,math,os,re,subprocess
from pathlib import Path
class AuditError(ValueError):pass
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def dump(p,v):Path(p).write_text(json.dumps(v,ensure_ascii=False,indent=2)+'\n')
def rows(p):
 op=gzip.open if str(p).endswith('.gz') else open
 with op(p,'rt') as f:return list(csv.DictReader(f,delimiter='\t'))
def table(p,data,fields=None):
 data=list(data);op=gzip.open if str(p).endswith('.gz') else open
 with op(p,'wt') as f:
  w=csv.DictWriter(f,fieldnames=fields or list(data[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(data)
def fasta(p):
 name=None;seq=[]
 with Path(p).open() as f:
  for l in f:
   if l.startswith('>'):
    if name is not None:yield name,''.join(seq).upper()
    name=l[1:].strip();seq=[]
   else:seq.append(l.strip())
 if name is not None:yield name,''.join(seq).upper()
def fastq(p):
 op=gzip.open if str(p).endswith('.gz') else open
 with op(p,'rt') as f:
  while True:
   h=f.readline()
   if not h:break
   s=f.readline().strip().upper();plus=f.readline();q=f.readline().strip()
   if not h.startswith('@') or not plus.startswith('+') or len(q)!=len(s) or not s:raise AuditError('invalid FASTQ '+str(p))
   yield h[1:].split()[0],s,q

def rc(s):return s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
def complexity(s,rules):
 c=collections.Counter(s);H=-sum((n/len(s))*math.log2(n/len(s)) for n in c.values()) if s else 0
 periodic=max([0]+[sum(ch==s[i%k] for i,ch in enumerate(s))/len(s) for k in range(1,min(rules.get('tandem_max_period',4),len(s))+1)]) if s else 1
 return H<rules['entropy_flag_below'] or (max(c.values())/len(s)>rules['max_base_fraction_flag_above'] if s else True) or periodic>rules.get('repeat_fraction_flag_above',0.8)
def trim_relation(raw,clean):
 if clean in raw:return 'EXACT_SUBSTRING',','.join(str(i) for i in range(len(raw)-len(clean)+1) if raw.startswith(clean,i))
 if rc(clean) in raw:return 'REVERSE_COMPLEMENT_SUBSTRING',''
 return 'SEQUENCE_DIVERGED',''
def adapter_overlap(seq,adapter,min_overlap):
 return max([0]+[j-i for i in range(len(adapter)) for j in range(i+min_overlap,len(adapter)+1) if adapter[i:j] in seq])
def run(cmd,log,stdout=None):
 with Path(log).open('w') as err:
  if stdout is not None:
   with Path(stdout).open('w') as out:q=subprocess.run(list(map(str,cmd)),stdout=out,stderr=err)
  else:q=subprocess.run(list(map(str,cmd)),stdout=err,stderr=err)
 if q.returncode:raise AuditError('tool failed; evidence retained: '+str(log))
def result_base(mod,c):return mod/c.get("output_directory","results/lineage")

def context(root,module="01c_mirtrace"):

 root=Path(root).resolve();m=json.loads((root/'config/mainline.json').read_text());mod=root/'modules'/module;cp=mod/'config/lineage_inputs.json';c=json.loads(cp.read_text())
 if m['version']!=root.name or Path(m['tree']).resolve()!=root or m['status']!='release_candidate' or c['producer_version']!=root.name:raise AuditError('candidate identity/frozen gate')
 if int(os.environ.get('SLURM_CPUS_PER_TASK','0'))!=c['cpus'] or int(os.environ.get('SLURM_MEM_PER_NODE','0'))!=c['memory_gib']*1024 or not os.environ.get('SLURM_JOB_ID'):raise AuditError('Slurm resource gate')
 if module=='01c_mirtrace' and (c['protocol']!='illumina' or c['rules']['core_nt']!=20):raise AuditError('unsupported raw-prefix contract; do not silently infer different protocols')
 if len({s['sample'] for s in c['samples']})!=len(c['samples']):raise AuditError('duplicate sample identity')
 return root,mod,cp,c

def seal(root,mod,cp,c,phase):
 dest=result_base(mod,c)/('sealed_'+phase+'.json')
 if dest.exists():raise AuditError('seal exists; do not overwrite')
 src=c['evidence_inputs'] if phase=='evidence' else c['posterior']['inputs']
 locked=[]
 for x in src:
  p=Path(x['path']);st=p.stat()
  if st.st_size!=x['bytes'] or st.st_mtime_ns!=x['mtime_ns']:raise AuditError('input changed since pre-registration '+str(p))
  h=sha(p)
  if x.get('expected_sha256') and h!=x['expected_sha256']:raise AuditError('known input hash mismatch '+str(p))
  locked.append(dict(x,sha256=h))
 d={'phase':phase,'config_sha256':sha(cp),'producer_sha256':{rel:sha(root/rel) for rel in c['producer_files']},'inputs':locked,'job':os.environ['SLURM_JOB_ID']};dest.parent.mkdir(parents=True,exist_ok=True);dump(dest,d);return d

def verify(root,mod,cp,c,phase,full=True):
 p=result_base(mod,c)/('sealed_'+phase+'.json');d=json.loads(p.read_text())
 if sha(cp)!=d['config_sha256']:raise AuditError('configuration changed after seal')
 for rel,h in d['producer_sha256'].items():
  if sha(root/rel)!=h:raise AuditError('producer changed after seal '+rel)
 for x in d['inputs']:
  p=Path(x['path']);st=p.stat()
  if st.st_size!=x['bytes'] or st.st_mtime_ns!=x['mtime_ns'] or (full and sha(p)!=x['sha256']):raise AuditError('sealed input changed '+str(p))
 return d

def host_hits(path,expected_ids):
 result={q:[] for q in expected_ids}
 with Path(path).open() as f:
  for l in f:
   a=l.rstrip('\n').split('\t')
   if len(a)<7 or a[0] not in result:raise AuditError('invalid Bowtie record')
   mm=len(a[7].split(',')) if len(a)>7 and a[7] else 0
   result[a[0]].append({'strand':a[1],'reference':a[2],'start0':int(a[3]),'mismatches':mm})
 return result

def host_state(hits):
 if not hits:return 'NO_HIT_WITHIN_RULE_NOT_PROOF_OF_EXOGENOUS'
 return ('EXACT' if min(h['mismatches'] for h in hits)==0 else 'ONE_MISMATCH')+('_MULTIPLE_BEST_LOCI' if len(hits)>1 else '_ONE_OBSERVED_BEST_LOCUS')
def posterior_ready(p):
 if p is None:return False
 needed={'clean_statistics','all_reads','assigned','ambiguous','features','counts','arms','precursors','representatives','main_features','read_statistics'}
 if set(p['files'])!=needed:raise AuditError('incomplete posterior input configuration')
 for x in p['inputs']:
  if not Path(x['path']).is_file():raise AuditError('configured posterior input missing '+x['path'])
 return True

def attribution(sample,clean_counts,assigned,ambiguous,seen07,main_ids,counts):
 out=collections.Counter();details=[]
 for seq,n in clean_counts.items():
  key=(sample,seq)
  if re.fullmatch('[ACGT]+',seq) is None:status='NOT_USABLE_NON_ACGT';feature='';total=0
  elif key not in seen07:raise AuditError('ACGT clean lineage sequence absent from accepted 07 input')
  elif key in assigned:
   r=assigned[key];total=int(r['abundance']);feature=r['mature_id'];status='ASSIGNED_MAIN' if feature in main_ids else 'ASSIGNED_OUTSIDE_MAIN'
   if n>total or total>int(counts[feature][sample]):raise AuditError('attribution exceeds accepted abundance/count')
  elif key in ambiguous:
   r=ambiguous[key];total=int(r['abundance']);feature=r['possible_mature_ids'];status='AMBIGUOUS_NOT_COUNTED'
   if n>total:raise AuditError('ambiguous attribution exceeds abundance')
  else:status='UNASSIGNED_IN_ACCEPTED_07';feature='';total=seen07[key]
  if status!='NOT_USABLE_NON_ACGT' and n>seen07[key]:raise AuditError('linked reads exceed accepted collapsed abundance')
  out[status]+=n;details.append({'sample':sample,'clean_sequence':seq,'linked_original_reads':n,'assignment':status,'feature_id':feature,'accepted_sequence_abundance':total})
 return dict(out),details
