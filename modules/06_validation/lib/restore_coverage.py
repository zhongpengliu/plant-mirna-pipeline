#!/usr/bin/env python3
"""Restore the selected official plots; independently audit, never remap or rescore."""
import argparse,collections,csv,html,itertools,json,os,re,shutil,subprocess,tempfile
from pathlib import Path
from coverage_assets import CoverageError,sha,ident,resolve_coverage,rna_interval,contribution
import pysam

def read(p):
 with Path(p).open() as f:return list(csv.DictReader(f,delimiter=',' if Path(p).suffix=='.csv' else '\t'))
def write(p,rows,fields=None):
 rows=list(rows)
 with Path(p).open('w') as f:
  w=csv.DictWriter(f,fieldnames=fields or list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def dump(p,v):Path(p).write_text(json.dumps(v,ensure_ascii=False,indent=2)+'\n')
def checked(cmd,**kw):
 q=subprocess.run(list(map(str,cmd)),stdout=subprocess.PIPE,stderr=subprocess.PIPE,universal_newlines=True,**kw)
 if q.returncode:raise CoverageError(str(cmd)+'\n'+q.stderr)
 return q.stdout

def run(root):
 root=Path(root).resolve();m=json.loads((root/'config/mainline.json').read_text());mod=root/'modules/06_validation';contract=mod/'config/coverage_inputs.json';c=json.loads(contract.read_text())
 if m['status']!='release_candidate' or m['version']!=root.name or Path(m['tree']).resolve()!=root or c['producer_version']!=root.name:raise CoverageError('candidate identity mismatch')
 if not os.environ.get('SLURM_JOB_ID') or int(os.environ.get('SLURM_CPUS_PER_TASK','0'))!=c['cpus'] or int(os.environ.get('SLURM_MEM_PER_NODE','0'))!=c['memory_gib']*1024:raise CoverageError('Slurm resource contract mismatch')
 def verify():
  for f in c['inputs']:
   p=Path(f['path'])
   if sha(p)!=f['sha256'] or p.stat().st_size!=f['bytes']:raise CoverageError('input changed '+str(p))
  for p,h in c['producer_sha256'].items():
   if sha(root/p)!=h:raise CoverageError('producer changed '+p)
 verify();by={f['id']:Path(f['path']) for f in c['inputs']};reps=read(by['representatives']);oldmap=read(by['pdf_map']);tiers={r['final_name']:r for r in read(by['tiers'])};features={r['sequence']:r for r in read(by['features'])};main={r['sequence'] for r in read(by['main_set'])};scores={r['name']:r for r in read(by['scores'])};libraries={r['library']:r['sample'] for r in read(by['libraries'])}
 ids=[ident(r['final_name']) for r in reps];cands=[ident(r['representative_candidate']) for r in reps]
 if len(set(ids))!=len(ids) or len(set(cands))!=len(cands) or len(ids)!=c['expected_precursors']:raise CoverageError('representative ID set mismatch')
 if {(r['final_name'],r['mirscore_id']) for r in oldmap}!={*zip(ids,cands)} or len(oldmap)!=len(ids)*2:raise CoverageError('original PDF map identity mismatch')
 out=mod/'results/coverage'
 if out.exists():raise CoverageError('refuse overwriting output')
 out.parent.mkdir(parents=True,exist_ok=True);tmp=Path(tempfile.mkdtemp(prefix='.coverage-',dir=str(out.parent)));(tmp/'pdf').mkdir();(tmp/'previews').mkdir();work=root/'work/coverage'/os.environ['SLURM_JOB_ID'];work.mkdir(parents=True,exist_ok=False)
 bam=pysam.AlignmentFile(str(by['bam']),'rb');lens=dict(zip(bam.references,bam.lengths));rgs=bam.header.to_dict().get('RG',[])
 if set(r['ID'] for r in rgs)!=set(libraries):raise CoverageError('BAM read groups mismatch')
 diffs={ca:{li:[0]*(lens[ca]+1) for li in libraries} for ca in cands};counts=collections.Counter();filtered=pysam.AlignmentFile(str(work/'audit.filtered.bam'),'wb',template=bam);flags=collections.Counter();rejections=collections.Counter()
 for a in bam.fetch(until_eof=True):
  ca=a.reference_name
  if ca not in diffs:continue
  flags[str(a.flag)]+=1;hit=contribution(a,lens[ca])
  if hit is None:rejections['filtered']+=1;continue
  li=a.get_tag('RG')
  if li not in libraries:raise CoverageError('unknown BAM library')
  s,e,w=hit;diffs[ca][li][s]+=w;diffs[ca][li][e]-=w;counts[(ca,li)]+=w
  # samtools depth independent check: expand only legacy condensed multiplicity in audit copy.
  for n in range(w):
   if w!=1:
    b=pysam.AlignedSegment.fromstring(a.to_string(),bam.header);b.query_name='audit_'+str(n)+'_'+a.query_name;b.set_tag('XW',None);filtered.write(b)
   else:filtered.write(a)
 filtered.close();bam.close();depth={ca:{li:list(itertools.accumulate(v[:-1])) for li,v in ld.items()} for ca,ld in diffs.items()};merged={ca:[sum(v) for v in zip(*ld.values())] for ca,ld in depth.items()}
 depthcmd=[c['tools']['samtools'],'depth','-aa','-q','0','-Q','0',str(work/'audit.filtered.bam')];p=subprocess.Popen(depthcmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,universal_newlines=True);positions=0
 for line in p.stdout:
  ca,pos,d=line.rstrip().split('\t')
  if ca in merged:
   if merged[ca][int(pos)-1]!=int(d):raise CoverageError('samtools depth disagreement '+line)
   positions+=1
 err=p.stderr.read()
 if p.wait() or positions!=sum(lens[ca] for ca in cands):raise CoverageError('samtools independent depth failed '+err)
 librarykeys=list(libraries);write(tmp/'coverage_depth.tsv',({'final_name':r['final_name'],'candidate':r['representative_candidate'],'rna_position_1based':i+1,'merged_absolute_depth':v,**{libraries[li]:depth[r['representative_candidate']][li][i] for li in librarykeys}} for r in reps for i,v in enumerate(merged[r['representative_candidate']])))
 write(tmp/'library_counts.tsv',({'final_name':r['final_name'],'candidate':r['representative_candidate'],'library':libraries[li],'weighted_alignment_records':counts[(r['representative_candidate'],li)],'covered_bases_sum':sum(depth[r['representative_candidate']][li])} for r in reps for li in librarykeys))
 audit=[];metadata=[];textdir=work/'pdf_text';textdir.mkdir()
 for r in reps:
  ca=r['representative_candidate'];name=r['final_name'];L=lens[ca];seq=r['submitted_seq'].upper().replace('U','T');sc=scores[ca]
  if len(seq)!=L or seq!=sc['precSeq'].upper().replace('U','T') or L!=int(r['submitted_end'])-int(r['submitted_start'])+1:raise CoverageError('hairpin identity/length mismatch '+name)
  arms={}
  for role,prefix,ss,se in [('mature','mature','mStart','mStop'),('other','other','msStart','msStop')]:
   a,b=rna_interval(r['submitted_start'],r['submitted_end'],r[prefix+'_start'],r[prefix+'_end'],r['strand']);arm=r[prefix+'_seq'].upper().replace('U','T')
   if seq[a-1:b]!=arm or (a,b)!=(int(sc[ss]),int(sc[se])):raise CoverageError('arm sequence/coordinate mismatch '+name+' '+role)
   f=features.get(arm)
   arms[role]={'start':a,'end':b,'main':arm in main,'kind':f['kind'] if f else 'NOT_QUANTIFIED','subtype':f['subtype'] if f else 'NOT_QUANTIFIED','mature_id':f['mature_id'] if f else ''}
  for figure in ('structure','coverage'):
   if figure=='structure':source=by['structure:'+name]
   else:source=resolve_coverage(c['coverage_dir'],ca)
   if source is None or source.suffix!='.pdf' or source!=by[figure+':'+name]:raise CoverageError('locked PDF source mismatch '+name)
   dest=tmp/'pdf'/(name+'.'+figure+'.pdf');shutil.copyfile(str(source),str(dest))
   if sha(dest)!=sha(source):raise CoverageError('PDF copy mismatch')
   txt=checked([c['tools']['gs'],'-q','-dBATCH','-dNOPAUSE','-sDEVICE=txtwrite','-sOutputFile=-',dest]);(textdir/(name+'.'+figure+'.txt')).write_text(txt)
   if figure=='coverage' and ('Depth of Coverage' not in txt or ca not in txt or not re.search(re.escape(ca)+r'\s*:\s*1\s*-\s*'+str(L),txt)):raise CoverageError('not expected coverage PDF '+name+' '+txt[-400:])
   audit.append(dict(final_name=name,mirscore_id=ca,figure=figure,source=str(source),exported='pdf/'+dest.name,sha256=sha(dest),status='EXPORTED'))
  t=tiers[name];d=merged[ca];metadata.append({'final_name':name,'candidate':ca,'chrom':r['chrom'],'genomic_strand':r['strand'],'submitted_start':r['submitted_start'],'submitted_end':r['submitted_end'],'length':L,'tier_provisional':r['tier_provisional'],'tier_final':t['tier'],'contamination_flag':t['contamination_flag'],'mature_id':arms['mature']['mature_id'],'mature_setA':arms['mature']['main'],'mature_kind':arms['mature']['kind'],'mature_rna_start':arms['mature']['start'],'mature_rna_end':arms['mature']['end'],'other_id':arms['other']['mature_id'],'other_setA':arms['other']['main'],'other_kind':arms['other']['kind'],'other_rna_start':arms['other']['start'],'other_rna_end':arms['other']['end'],'alignment_records':sum(counts[(ca,li)] for li in librarykeys),'depth_sum':sum(d),'max_depth':max(d),'covered_positions':sum(v>0 for v in d),'coverage_pdf':'pdf/'+name+'.coverage.pdf'})
 write(tmp/'PDF_MAP.tsv',audit);write(tmp/'coverage_metadata.tsv',metadata)
 examples=[]
 for strand in ('+','-'):
  rs=sorted((r for r in metadata if r['genomic_strand']==strand),key=lambda r:(r['depth_sum'],r['final_name']))
  for category,r in [('low',rs[0]),('high',rs[-1])]:
   target=tmp/'previews'/(r['final_name']+'.png');checked([c['tools']['gs'],'-q','-dBATCH','-dNOPAUSE','-sDEVICE=png16m','-r100','-dFirstPage=1','-dLastPage=1','-sOutputFile='+str(target),tmp/r['coverage_pdf']]);examples.append({'category':strand+category,**r,'preview':'previews/'+target.name})
 write(tmp/'examples.tsv',examples)
 description='官方strucVis覆盖着色图；9小RNA文库合并绝对深度（非RPM/CPM），log10颜色标尺。181前体审计全集≠157主成熟序列。plus为转录方向发夹；基因组负链局部i=end-g+1。精确匹配多重比对不作1/NH分摊，不新去重；按历史strucVis过滤，仅用于复核图、不改生物分析计数。Tier/污染和两臂SetA/共享状态见表；False不等于失败。'
 links=''.join('<tr>'+''.join('<td>'+html.escape(str(r[k]))+'</td>' for k in ['final_name','candidate','genomic_strand','tier_final','contamination_flag','mature_setA','mature_kind','other_setA','other_kind','alignment_records','max_depth'])+'<td><a href="'+r['coverage_pdf']+'">coverage PDF</a></td></tr>' for r in metadata)
 (tmp/'COVERAGE.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>Coverage audit</title><h1>06 Coverage</h1><p>'+description+'</p><p>表列：ID/candidate/基因组链/Tier/污染/mature SetA/kind/other SetA/kind/比对数/max depth/PDF。</p><a href="coverage_depth.tsv">逐碱基9库深度</a> <a href="coverage_metadata.tsv">身份和坐标</a><table border="1">'+links+'</table></html>')
 (tmp/'README.md').write_text(description+'\n\n原图字节复用；原NOT_AVAILABLE是文件名解析缺陷，不是无覆盖。上游miRScore评分计数与strucVis过滤并非同一口径，不互相冒充；不重新定义统计分母。RNAplots结构图另存，不当作coverage。\n')
 verify();dump(tmp/'acceptance.json',{'status':'PASS','job':os.environ['SLURM_JOB_ID'],'expected_precursors':len(ids),'coverage_pdfs':len(ids),'structure_pdfs':len(ids),'coordinates_and_arms_checked':len(ids)*2,'genomic_strands':dict(collections.Counter(r['strand'] for r in reps)),'libraries':libraries,'independent_samtools_depth_positions':positions,'selected_BAM_flag_counts':dict(flags),'filtered_alignment_records':dict(rejections),'max_depth':max(r['max_depth'] for r in metadata),'minimum_max_depth':min(r['max_depth'] for r in metadata),'zero_coverage_precursors':[r['final_name'] for r in metadata if not r['depth_sum']],'examples':examples,'inputs':c['inputs'],'contract_sha256':sha(contract),'test_log_sha256':sha(mod/'logs'/('coverage.tests.'+os.environ['SLURM_JOB_ID']+'.txt')),'old_scientific_counts_modified':False,'normalization':'absolute historical strucVis depth, no RPM, no fractional mapping or new deduplication'})
 dump(tmp/'output_manifest.json',{str(p.relative_to(tmp)):sha(p) for p in sorted(tmp.rglob('*')) if p.is_file()});tmp.rename(out);print(json.dumps({'coverage_output':str(out),'coverage_pdfs':len(ids),'independent_positions':positions,'job':os.environ['SLURM_JOB_ID']},ensure_ascii=False))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);a=p.parse_args();run(a.root)
