#!/usr/bin/env python3
"""Read-only accepted-source reporting. No sequence processing or analysis recomputation."""
import argparse,collections,csv,datetime,hashlib,html,json,os,re,shutil,sys,tempfile
from pathlib import Path
from html.parser import HTMLParser
class ContractError(ValueError):pass
def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
def dump(p,d):Path(p).write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
def rows(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def safe_relative(value):
 p=Path(value)
 if p.is_absolute() or '..' in p.parts or not p.parts:raise ContractError('unsafe bundle destination: '+value)
 return p

def verify(root,contract_path):
 root=Path(root).resolve(); c=json.loads(Path(contract_path).read_text());m=json.loads((root/'config/mainline.json').read_text())
 if c.get('schema_version')!=1:raise ContractError('unsupported report contract')
 if m.get('version')!=root.name or Path(m.get('tree','')).resolve()!=root:raise ContractError('producer version/root identity mismatch')
 if m.get('status')!='release_candidate':raise ContractError('report execution requires writable candidate, never frozen published tree')
 if '12_report' in m.get('do_not_start',[]):raise ContractError('12 forbidden by mainline gate')
 if c.get('producer_version')!=m['version']:raise ContractError('contract producer version mismatch')
 if m.get('main_analysis',{}).get('differential_routes')!=c['expected']['routes']:raise ContractError('mainline route mismatch')
 for rel,expected in c['producer_sha256'].items():
  if sha(root/safe_relative(rel))!=expected:raise ContractError('producer changed after preregistration: '+rel)
 names=set();destinations=set()
 for f in c['files']:
  if f['id'] in names:raise ContractError('duplicate artifact id')
  names.add(f['id']);dest=str(safe_relative(f['dest']))
  if dest in destinations:raise ContractError('duplicate artifact destination')
  destinations.add(dest);p=Path(f['path'])
  if not p.is_file() or sha(p)!=f['sha256'] or p.stat().st_size!=f['bytes']:raise ContractError('input identity/hash mismatch: '+f['id'])
 for mod in c['modules']:
  p=Path(mod['evidence'])
  if not p.exists() or sha(p)!=mod['sha256']:raise ContractError('module acceptance evidence mismatch: '+mod['module'])
 return c,m

def verify_coverage(c,pdf):
 expected=c['expected'].get('coverage_precursors')
 if expected is None:return
 coverage=[r for r in pdf if r['figure']=='coverage']
 if len(coverage)!=expected or len({r['final_name'] for r in coverage})!=expected or any(r['status']!='EXPORTED' for r in coverage):raise ContractError('coverage ID/status mismatch')
 by={f['id']:f for f in c['files']};audit=json.loads(Path(by['coverage_acceptance']['path']).read_text())
 if audit['status']!='PASS' or audit['coverage_pdfs']!=expected or audit['coordinates_and_arms_checked']!=expected*2 or audit['old_scientific_counts_modified']:raise ContractError('coverage acceptance mismatch')
 base=Path(by['pdf_map']['dest']).parent;destinations={f['dest']:f for f in c['files']}
 for row in pdf:
  if row['status']!='EXPORTED':continue
  dest=str(base/safe_relative(row['exported']));f=destinations.get(dest)
  if not f or f['sha256']!=row['sha256']:raise ContractError('unbundled/wrong coverage or structure PDF')

def lineage_summary(c,mir):
 by={x['id']:Path(x['path']) for x in c['files']}
 if 'lineage_impact' not in by:return [],None
 ev=json.loads(by['lineage_evidence'].read_text());ea=json.loads(by['lineage_early_acceptance'].read_text());im=json.loads(by['lineage_impact'].read_text());ia=json.loads(by['lineage_impact_acceptance'].read_text());expected=c['expected']['lineage']
 if ea['status']!='FORWARD_QC_ACCEPTED_ADVISORY_ONLY' or ea['downstream_inputs_accessed'] or ea['filtering']:raise ContractError('early lineage QC violated forward/advisory contract')
 if ia['owner']!='07_quantification' or not ia['no_reverse_call_to_01c'] or ia['filtering_or_count_recomputation']:raise ContractError('lineage posterior ownership/processing mismatch')
 if im['status']!='ASSESSED':raise ContractError('configured lineage posterior not assessed')
 if set(ev['libraries'])!={r['sample'] for r in mir} or len(ev['libraries'])!=expected['libraries'] or set(im['libraries'])!=set(ev['libraries']):raise ContractError('lineage library identity mismatch')
 out=[]
 for r in mir:
  name=r['sample'];e=ev['libraries'][name];v=im['libraries'][name]
  if int(r['reads'])!=e['raw_reads'] or int(r['unexpected_clade_reads'])!=e['unexpected_qc_reads'] or int(r['clade_informative_reads'])!=e['clade_informative']:raise ContractError('lineage old/new QC counts mismatch')
  out.append({'sample':name,'unexpected_qc_reads':e['unexpected_qc_reads'],'core_host_compatible':e['host_compatible_core_qc_reads'],'full_host_compatible':e['host_compatible_full_qc_reads'],'clean_linked_reads':v['linked_clean_reads'],'main_count_contribution':v['main_count_contribution'],'origin':'UNRESOLVED_CATALOG_MATCH_NOT_CONTAMINATION_PROOF'})
 total=sum(r['main_count_contribution'] for r in out)
 if total!=im['main_count_contribution'] or total!=ia['main_count_contribution'] or total!=expected['main_count_contribution']:raise ContractError('lineage accepted count impact mismatch')
 return out,total

def summarize(c):
 by={x['id']:Path(x['path']) for x in c['files']};e=c['expected']
 mature=sum(l.startswith('>') for l in by['mature'].read_text().splitlines())
 if mature!=e['mature_sequences']:raise ContractError('mature FASTA count mismatch')
 de=rows(by['de_summary']);ora=rows(by['scientific_summary']);priority=rows(by['priority']);pre=rows(by['degradome_preprocessing']);links=rows(by['degradome_summary'])
 for table in [de,ora,priority,links]:
  for r in table:
   if r.get('route') and r['route'] not in e['routes']:raise ContractError('unexpected differential route')
 ora_files=[x for x in c['files'] if x.get('kind')=='ora_table']
 if len(ora)!=e['ora_tables'] or len(ora_files)!=e['ora_tables']:raise ContractError('ORA table count mismatch')
 if len(pre)!=e['degradome_libraries']:raise ContractError('degradome library count mismatch')
 for r in pre:
  if r['selected_adapter']!=e['adapter'] or r['adapter_qc_status']!='PASS':raise ContractError('adapter processing/QC contradiction')
  if r['umi_extracted']!='NO' or r['deduplicated']!='NO':raise ContractError('unexpected UMI extraction/deduplication')
 groups=dict(collections.Counter(r['priority_group'] for r in priority))
 if groups!=e['priority_groups'] or len(priority)!=e['priority_rows']:raise ContractError('priority grouping mismatch')
 if any(r['target_expression_evidence']!='NOT_ASSESSED' for r in priority):raise ContractError('unreviewed expression evidence')
 survey=json.loads(by['structure'].read_text());accept=json.loads(by['structure_acceptance'].read_text())
 if len(survey['libraries'])!=e['degradome_libraries'] or survey['processing_eligible']:raise ContractError('structure processing contract changed')
 count_checks=0
 for lib in survey['libraries']:
  if lib['decision']['status']!='INDETERMINATE' or lib['molecular_umi']!='INDETERMINATE':raise ContractError('structure conclusion changed: re-review required')
  for group in lib['groups']:
   for row in group['scan']['rows']+[group['scan']['terminal_control']]:
    co=row['counts']
    if not co['verified'] or co['mapped']!=co['sam_mapped'] or co['mapped']!=co['mapped_candidates']-co['multimapped_suppressed']:raise ContractError('Bowtie/SAM evidence inconsistent')
    count_checks+=1
 # Acceptance includes the terminal negative-control alignment as well as offset scans.
 if count_checks!=e['alignment_checks']:raise ContractError('alignment record count mismatch')
 if accept['simulation_cases']!=e['simulation_cases'] or not accept['simulation_passed'] or accept['real_alignment_count_checks']!=e['alignment_checks']:raise ContractError('structure acceptance mismatch')
 if sha(by['structure'])!=accept['result_sha256']:raise ContractError('structure acceptance hash mismatch')
 transcript_match=re.search(r'转录本输入[：:]\s*(\d+)',by['target_summary'].read_text())
 if not transcript_match or int(transcript_match.group(1))!=e['transcripts']:raise ContractError('accepted transcript count mismatch')
 pdf=rows(by['pdf_map']);pdf_counts=collections.Counter((r['figure'],r['status']) for r in pdf);verify_coverage(c,pdf)
 mir=rows(by['mirtrace']);lineage,lineage_total=lineage_summary(c,mir);out=[]
 for lib in survey['libraries']:
  out.append({'sample':lib['sample'],'five_prime':lib['decision']['status'],'confidence':lib['decision']['confidence'],'header_umi':lib['header_umi'],'inline_umi':lib['inline_umi'],'molecular_umi':lib['molecular_umi'],'candidate_offsets':lib['decision']['candidate_offsets']})
 return {'lineage_audit':lineage,'lineage_main_contribution':lineage_total,'mature_sequences':mature,'transcripts':int(transcript_match.group(1)),'routes':e['routes'],'ora_tables':len(ora_files),'priority_rows':len(priority),'priority_groups':groups,'simulation_cases':accept['simulation_cases'],'alignment_checks_accepted':accept['real_alignment_count_checks'],'alignment_records_independently_verified':count_checks,'de_summary':de,'degradome_preprocessing':pre,'degradome_support':links,'enrichment_summary':ora,'structure_libraries':out,'mirtrace':mir,'pdf_availability':[{'figure':k[0],'status':k[1],'count':v} for k,v in sorted(pdf_counts.items())],'coverage_pdf_exported':sum(v for (fig,st),v in pdf_counts.items() if fig=='coverage' and st=='EXPORTED'),'coverage_pdf_missing':sum(v for (fig,st),v in pdf_counts.items() if fig=='coverage' and st!='EXPORTED')}

def mdtable(data,keys):
 return ['| '+' | '.join(keys)+' |','| '+' | '.join(['---']*len(keys))+' |']+['| '+' | '.join(str(r.get(k,'')).replace('|',';').replace('\n',' ') for k in keys)+' |' for r in data]
def htable(data,keys):
 esc=lambda x:html.escape(str(x))
 return '<table><thead><tr>'+''.join('<th>'+esc(k)+'</th>' for k in keys)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+esc(r.get(k,''))+'</td>' for k in keys)+'</tr>' for r in data)+'</tbody></table>'

class LinkParser(HTMLParser):
 def __init__(self):super().__init__();self.links=[];self.tags=[]
 def handle_starttag(self,tag,attrs):
  self.tags.append(tag)
  for k,v in attrs:
   if k in ['href','src']:self.links.append(v)
def validate_report(out):
 out=Path(out);parser=LinkParser();parser.feed((out/'REPORT.html').read_text())
 for tag in ['html','head','body','table']:
  if tag not in parser.tags:raise ContractError('HTML missing '+tag)
 for l in parser.links:
  if l.startswith('#'):continue
  if ':' in l:raise ContractError('report is not portable/local-only: '+l)
  target=out/safe_relative(l)
  if not target.is_file():raise ContractError('broken report link '+l)
 manifest=json.loads((out/'output_manifest.json').read_text())
 for rel,sp in manifest.items():
  p=out/safe_relative(rel)
  if sha(p)!=sp['sha256'] or p.stat().st_size!=sp['bytes']:raise ContractError('report output changed '+rel)
 return {'html_parse':'PASS','local_links_verified':len(parser.links),'output_files_verified':len(manifest)}

def build(root,contract_path,output=None):
 root=Path(root).resolve();c,m=verify(root,contract_path);summary=summarize(c)
 out=Path(output) if output else root/'modules/12_report/results/report'
 out=out.resolve()
 try:out.relative_to(root)
 except ValueError:raise ContractError('report output must be inside candidate')
 if out.exists():raise ContractError('refuse overwrite; archive failed output explicitly before rerun')
 out.parent.mkdir(parents=True,exist_ok=True)
 tmp=Path(tempfile.mkdtemp(prefix='.report-staging-',dir=str(out.parent)))
 try:
  for f in c['files']:
   dest=tmp/safe_relative(f['dest']);dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(f['path'],str(dest))
  shutil.copyfile(root/'config/mainline.json',tmp/'producer_mainline.json');shutil.copyfile(contract_path,tmp/'input_contract.json')
  dump(tmp/'report_summary.json',summary)
  module_rows=[{'module':x['module'],'status':x.get('status','REUSED_ACCEPTED'),'source_root':x['source_root'],'evidence':x['evidence'],'sha256':x['sha256']} for x in c['modules']]
  with (tmp/'module_status.tsv').open('w') as f:
   w=csv.DictWriter(f,fieldnames=list(module_rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(module_rows)
  now=datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat()
  title='植物miRNA计算结果交付报告 / '+m['version']
  coverage_note=('Coverage PDFs已恢复导出并验收：'+str(summary['coverage_pdf_exported'])+'张官方strucVis覆盖图，0缺失；该计数为前体审计范围，不等于主成熟序列数。9小RNA文库合并绝对深度（非RPM/CPM），多重精确匹配不作分数权重，不新去重；逐库数据、坐标/链、Tier/污染/SetA身份见coverage附件。原图字节复用，未重跑生物分析。' if summary['coverage_pdf_missing']==0 and summary['coverage_pdf_exported']>0 else 'Coverage PDFs仍缺失，按PDF_MAP逐项统计；结构PDF不等于coverage。')
  lineage_note=('miRTrace已完成九库统一前向QC和07后续计数影响审计，发现核心范围对157直接计数贡献为'+str(summary['lineage_main_contribution'])+'。来源仍不确定，仅QC提醒、不新增污染过滤；需同时看all-input和clade-informative分母，不能当全库污染率。' if summary['lineage_audit'] else '谱系后验审计未配置，计数影响待评估，不记成0；不据目录标签自动过滤。')
  paragraphs=[('交付范围与读法','本报告为AUDIT_SUMMARY（可浏览的审计与科学结果摘要），高于旧MINIMAL状态清单，但不是完整重绘的交互式科研报告。只消费已验收结果，不重算01–11。主集及路线见核心数字表；上游作业/版本由输入来源表及随附验收文件溯源。完成的是本模块报告产物，不代表端到端科研目标或实验验证完成。'),('降解组状态解释','AUTO不是未检测：3′接头'+c['expected']['adapter']+'已识别、fastp剪切、残留复查PASS。历史输入/结果仍保留AUTO、UNKNOWN、preliminary字段，不改写原始元数据。支持范围的header/inline UMI模式未检出；三库5′结构及分子UMI INDETERMINATE，调查结论有效、不是数据不合格；未额外5′剪切、不去重。降解组计算结果按当前处理假设交付，不能宣称无UMI。'),('独立科学限制','固定Viridiplantae-only eggNOG7快照；emapper beta与GO计算转移IEA限制保留。11为单侧精确超几何ORA/完整BH与待实验证据分组，不是实验验证；target_expression_evidence=NOT_ASSESSED，不宣称靶表达反相关。77729/77730仅归档，不作主分析；旧77740结构判断撤回，77742失败保留。'),('主集与差异分析分母','核心数字中的主集是主预测输入的成熟序列数，不等于每个比较进入DE模型或显著差异的序列数；DE retained/up/down按下表原值展示。多工具支持按位点/组合分层，软件数量不是独立实验证据。'),('已知缺口与停止边界',''+coverage_note+lineage_note+'5′结构/UMI不可辨识不因生成报告消失。本报告不把目录标签/主机无命中当作污染证明；本报告不替代完整交互图表、重绘全部T-plots、湿实验或目标表达验证。')]
  metrics=[{'metric':k,'value':json.dumps(summary[k],ensure_ascii=False) if isinstance(summary[k],(dict,list)) else summary[k]} for k in ['mature_sequences','transcripts','routes','ora_tables','priority_rows','priority_groups','simulation_cases','alignment_checks_accepted','alignment_records_independently_verified','coverage_pdf_missing']]
  sections=[('核心数字',metrics,['metric','value']),('模块结果来源（只读复用，不伪造本树重跑）',module_rows,['module','status','source_root','evidence']),('08差异表达',summary['de_summary'],['comparison','retained','padj_NA','up','down']),('10接头与历史处理记录',summary['degradome_preprocessing'],['sample','input_reads','clean_reads','adapter_mode','selected_adapter','adapter_trimmed_reads','adapter_qc_status','umi_status','umi_extracted','deduplicated']),('10分比较切割支持',summary['degradome_support'],['route','comparison','differential_features','differential_features_with_cleavage','differential_features_with_cleavage_in_compared_conditions']),('统一结构调查',summary['structure_libraries'],['sample','five_prime','confidence','header_umi','inline_umi','molecular_umi','candidate_offsets']),('11 ORA全部已验收表摘要',summary['enrichment_summary'],['route','comparison','set','family','foreground_genes','universe_genes','hypotheses','significant_BH_lt_0_05']),('06 PDF可用性（非主集专属计数）',summary['pdf_availability'],['figure','status','count']),('miRTrace全部样本与明确分母',summary['mirtrace'],['sample','reads','clade_informative_reads','unexpected_clade_reads','unexpected_clade_pct_all_input','unexpected_clade_pct_clade_informative'])]
  if summary['lineage_audit']:sections.append(('01c前向QC → 07后续计数影响（不回调、不删reads）',summary['lineage_audit'],['sample','unexpected_qc_reads','core_host_compatible','full_host_compatible','clean_linked_reads','main_count_contribution','origin']))
  md=['# '+title,'','生成时间：'+now+'（Asia/Shanghai）','']
  hs=['<!DOCTYPE html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>'+html.escape(title)+'</title><style>body{font:15px sans-serif;line-height:1.6;margin:2em;max-width:1500px}table{border-collapse:collapse;display:block;overflow:auto;margin:1em 0}th,td{border:1px solid #ccc;padding:.35em;vertical-align:top}th{background:#eaf2f8}h1,h2{color:#17365d}code{overflow-wrap:anywhere}</style></head><body><h1>'+html.escape(title)+'</h1><p>'+html.escape(now)+' Asia/Shanghai</p>']
  for title,text in paragraphs:md+=['## '+title,'',text,''];hs+=['<h2>'+html.escape(title)+'</h2><p>'+html.escape(text)+'</p>']
  for title,data,keys in sections:md+=['## '+title,'']+mdtable(data,keys)+[''];hs+=['<h2>'+html.escape(title)+'</h2>',htable(data,keys)]
  supporting=next(x for x in c['files'] if x['id']=='target_summary');text=Path(supporting['path']).read_text()
  md+=['## 09原始分层支持摘要','','```',text,'```',''];hs+=['<h2>09原始分层支持摘要</h2><pre>'+html.escape(text)+'</pre>']
  md+=['## P1–P4的含义','','P1：比较内cat0/1切割支持；P2：比较内cat2/3；P3：多工具预测支持；P4：预测层。均非实验验证；不合并成随意综合分数。','','## 可下载已核验文件','']
  hs+=['<h2>P1–P4</h2><p>P1：比较内cat0/1；P2：比较内cat2/3；P3：多工具预测支持；P4：预测层。均非实验验证；不合并成随意综合分数。</p><h2>可下载已核验文件</h2><ul>']
  for f in c['files']:
   md+=['- ['+f['id']+']('+f['dest']+') SHA256 `'+f['sha256']+'`'];hs+=['<li><a href="'+html.escape(f['dest'],quote=True)+'">'+html.escape(f['id'])+'</a> <code>'+f['sha256']+'</code></li>']
  hs+=['</ul></body></html>'];(tmp/'REPORT.md').write_text('\n'.join(md)+'\n');(tmp/'REPORT.html').write_text('\n'.join(hs)+'\n')
  dump(tmp/'provenance.json',{'producer_root':str(root),'producer_version':m['version'],'producer_status_at_execution':m['status'],'producer_mainline_sha256':sha(root/'config/mainline.json'),'input_contract_sha256':sha(contract_path),'slurm_job_id':os.environ.get('SLURM_JOB_ID'),'slurm_cpus_per_task':os.environ.get('SLURM_CPUS_PER_TASK'),'slurm_mem_per_node':os.environ.get('SLURM_MEM_PER_NODE'),'generated_at':now,'timezone':'Asia/Shanghai','report_scope':'AUDIT_SUMMARY','not_experimental_validation':True,'no_analysis_recomputation':True})
  manifest={str(p.relative_to(tmp)):{'sha256':sha(p),'bytes':p.stat().st_size} for p in sorted(tmp.rglob('*')) if p.is_file()};dump(tmp/'output_manifest.json',manifest)
  check=validate_report(tmp)
  # A final input recheck prevents time-of-check/time-of-use changes from passing.
  verify(root,contract_path);tmp.rename(out)
  return {'report':str(out),'validation':check,'summary':{k:summary[k] for k in ['mature_sequences','ora_tables','priority_rows','priority_groups','coverage_pdf_missing']}}
 except Exception:
  # Keep failed staging evidence, never delete or silently overwrite results.
  print('Failed staging retained: '+str(tmp),file=sys.stderr);raise

def main():
 p=argparse.ArgumentParser();p.add_argument('command',choices=['check','build','validate']);p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[3]);p.add_argument('--contract',type=Path);p.add_argument('--output',type=Path);a=p.parse_args()
 c=a.contract or a.root/'modules/12_report/config/report_inputs.json'
 try:
  if a.command=='validate':v=validate_report(a.output or a.root/'modules/12_report/results/report')
  elif a.command=='check':cfg,_=verify(a.root,c);s=summarize(cfg);v={'input_gate':'PASS','mature_sequences':s['mature_sequences'],'ora_tables':s['ora_tables'],'priority_rows':s['priority_rows']}
  else:v=build(a.root,c,a.output)
  print(json.dumps(v,ensure_ascii=False));return 0
 except (ContractError,OSError,KeyError,ValueError) as e:print('REPORT CONTRACT FAILED: '+str(e),file=sys.stderr);return 2
if __name__=='__main__':sys.exit(main())
