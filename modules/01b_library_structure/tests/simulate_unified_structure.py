#!/usr/bin/env python3
"""Known truth simulation, REAL FASTQ -> same aligner + decision chain; executes only in Slurm."""
import sys,json,random,subprocess,hashlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
from unified_alignment import scan_queries,map_queries,parse_summary,sam_counts
from unified_rules import decide,aggregate

def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def simulate(outdir,rules,threads=4):
    out=Path(outdir);out.mkdir(parents=True,exist_ok=True)
    rng=random.Random(192837)
    ref=''.join(rng.choice('ACGT') for _ in range(200000))
    fa=out/'reference.fa';fa.write_text('>synthetic_truth\n'+ref+'\n')
    prefix=out/'index'
    p=subprocess.run(['bowtie-build','--quiet',str(fa),str(prefix)],stdout=subprocess.PIPE,stderr=subprocess.PIPE,universal_newlines=True)
    if p.returncode:raise RuntimeError(p.stderr)
    n=600
    clean=[ref[rng.randrange(100,len(ref)-150):][:47] for _ in range(n)]
    def dna(k):return ''.join(rng.choice('ACGT') for _ in range(k))
    def mutate(s,positions):
        a=list(s)
        for k in positions:a[k]=rng.choice([b for b in 'ACGT' if b!=a[k]])
        return ''.join(a)
    cases=[]
    def add(name,seqs,truth,expected,offset=None):cases.append((name,seqs,truth,expected,offset))
    add('clean',clean,'no technical prefix','NO_DECISIVE_5P_SIGNAL')
    for k in (1,3,5,7):
        add('prefix_'+str(k),[dna(k)+s for s in clean],dict(prefix_length=k,molecular_umi=False),'SUSPECTED_NONREFERENCE_5P',k)
    add('prefix_near_boundary',[dna(11)+s for s in clean],dict(prefix_length=11),'INDETERMINATE')
    add('prefix_at_boundary',[dna(rules['max_offset'])+s for s in clean],dict(prefix_length=rules['max_offset']),'INDETERMINATE')
    add('prefix_beyond_scan',[dna(16)+s for s in clean],dict(prefix_length=16),'INDETERMINATE')
    add('three_prime_extra',[s+dna(6) for s in clean],dict(extra_3p=6),'NO_DECISIVE_5P_SIGNAL')
    add('ordinary_longer',[s+ref[100+i:104+i] for i,s in enumerate(clean)],'normal read length extension','NO_DECISIVE_5P_SIGNAL')
    add('ordinary_mixed_lengths',[s if i%2 else s[:43] for i,s in enumerate(clean)],'normal length mixture','NO_DECISIVE_5P_SIGNAL')
    add('uniform_errors',[mutate(s,[j for j in range(len(s)) if rng.random()<0.025]) for s in clean],dict(sequencing_error_rate=0.025),'NO_DECISIVE_5P_SIGNAL')
    # Initial two cycles corrupted is sequence-identical to nonreference prefix. Must not infer molecular UMI or allow trimming.
    add('front_errors',[mutate(s,[0,1]) for s in clean],dict(front_errors=2,technical_prefix=False),'SUSPECTED_NONREFERENCE_5P',2)
    add('low_complexity',['A'*47 for _ in clean],dict(low_complexity=True),'INDETERMINATE')
    add('short_reads',[s[:25] for s in clean],dict(too_short=True),'INDETERMINATE')
    # At least two mismatches in trailing positions: cropping a VARIABLE-length query improves full read mapping;
    # fixed-length windows must not falsely identify a 5p prefix.
    shortening=[mutate(s,[0,42]) for s in clean]
    add('shortening_improves_not_prefix',shortening,dict(distributed_errors=[0,42]),'SUSPECTED_NONREFERENCE_5P',1)
    # This intentionally gives prefix-like data but semantic INDETERMINATE and never processing eligible.
    records=[];failures=[];case_decisions={}
    for name,seqs,truth,expected,k in cases:
        fq=out/(name+'.fq')
        fq.write_text(''.join('@s'+str(i)+'\n'+s+'\n+\n'+'I'*len(s)+'\n' for i,s in enumerate(seqs)))
        # Round-trip actual FASTQ so testing includes sequence storage and parsing.
        ls=fq.read_text().splitlines();actual=[ls[i+1] for i in range(0,len(ls),4)]
        scan=scan_queries(actual,str(prefix),rules,threads);call=decide(scan,rules);case_decisions[name]=call
        ok=call['status']==expected and (k is None or call['candidate_offsets']==[k])
        # All sequenced prefix/error indistinguishability cases must remain unknown technical / UMI identity.
        ok=ok and call['molecular_umi']=='INDETERMINATE' and call['technical_identity']=='INDETERMINATE' and not call['processing_eligible'] and not call['must_recompute']
        record=dict(case=name,truth=truth,expected_status=expected,expected_offset=k,decision=call,scan=scan,fastq_sha256=digest(fq),passed=ok)
        records.append(record)
        if not ok:failures.append(dict(case=name,expected=expected,got=call))
    # Ordinary sequence errors: full query -v0 mapping improves after clipping 5p 8 bases;
    # fixed 24mers negative has no jump (use uniform_errors real sequences).
    seqs=cases[[x[0] for x in cases].index('uniform_errors')][1]
    full,cf=map_queries([(str(i),s) for i,s in enumerate(seqs)],str(prefix),threads)
    cropped,cc=map_queries([(str(i),s[8:]) for i,s in enumerate(seqs)],str(prefix),threads)
    short_negative=dict(full_rate=len(full)/n,cropped_rate=len(cropped)/n,
                       fixed_length_decision=case_decisions['uniform_errors'],passed=len(cropped)>len(full) and case_decisions['uniform_errors']['status']=='NO_DECISIVE_5P_SIGNAL')
    if not short_negative['passed']:failures.append(dict(case='variable_query_shortening_negative',evidence=short_negative))
    # Header model should not classify Illumina numeric coordinates or sample labels as UMI.
    from survey_models import header_umi_evidence,inline_umi_after_adapter,trim_adapter
    header_negative=header_umi_evidence(['instrument:1:flow:2:1101:1234:5678 1:N:0:ATCG' for _ in range(n)])
    header_positive=header_umi_evidence(['instrument:'+str(i)+' RX:Z:'+dna(10) for i in range(n)])
    if header_negative['passed'] or not header_positive['passed']:failures.append(dict(case='header_patterns'))
    # Full preprocessing evidence: append actual accepted adapter + random suffix, trim in memory, map.
    adapter='TGGAATTCTCGGGTGCCAAGG'
    trim_inputs=[s+adapter+dna(10) for s in clean]
    ins=[trim_adapter(s,adapter)[0] for s in trim_inputs]
    trim_call=decide(scan_queries(ins,str(prefix),rules,threads),rules)
    if trim_call['status']!='NO_DECISIVE_5P_SIGNAL':failures.append(dict(case='adapter_preprocessing_chain',got=trim_call))
    # Generic batch/length stratification: all predetermined strata remain in aggregate, not best-batch selection.
    groups=[dict(group='head:length47',decision=case_decisions['clean']),dict(group='tail:length52',decision=case_decisions['prefix_5'])]
    mixed=aggregate(groups)
    if mixed['status']!='INDETERMINATE' or not mixed['heterogeneity'] or mixed['must_recompute']:failures.append(dict(case='mixed_file_batch_aggregation',got=mixed))
    conflict=aggregate([dict(decision=case_decisions['prefix_3']),dict(decision=case_decisions['prefix_7'])])
    if conflict['candidate_offsets']!=[3,7] or conflict['status']!='INDETERMINATE':failures.append(dict(case='conflicting_offsets',got=conflict))
    # No summary fallback: parser formats and independent mismatch detection covered separately.
    for summary in ['# reads processed: 20\n# reads with at least one alignment: 13 (65%)', '# reads processed: 20\n# reads with at least one reported alignment: 13 (65%)']:
        if parse_summary(summary)['mapped']!=13:failures.append(dict(case='summary_formats'))
    try:parse_summary('missing')
    except RuntimeError:pass
    else:failures.append(dict(case='missing_summary_must_fail'))
    # Real repeated-reference test: -m1 summary includes suppressed reads; SAM must exclude them.
    repeated=out/'repeated_reference.fa'
    repeated.write_text('>a\n'+ref+'\n>b\n'+ref+'\n')
    ri=out/'repeated_index'
    p=subprocess.run(['bowtie-build','--quiet',str(repeated),str(ri)],stdout=subprocess.PIPE,stderr=subprocess.PIPE,universal_newlines=True)
    if p.returncode:raise RuntimeError(p.stderr)
    repeat_hits,repeat_counts=map_queries([(str(i),s[:rules['query_length']]) for i,s in enumerate(clean)],str(ri),threads)
    if repeat_hits or repeat_counts['multimapped_suppressed']!=n or not repeat_counts['verified']:
        failures.append(dict(case='real_multimap_summary_sam',counts=repeat_counts))
    # Actual ordered FASTQ batches, same single-pass window sampler as production.
    from survey_io import stratified_sample
    batch=out/'ordered_batches.fq'
    tagged=[dna(5)+s for s in clean]
    batch_reads=clean+clean+tagged
    batch.write_text(''.join('@b'+str(i)+'\n'+s+'\n+\n'+'I'*len(s)+'\n' for i,s in enumerate(batch_reads)))
    windows,_=stratified_sample(batch,len(batch_reads),n,('head','middle','tail'))
    batch_groups=[]
    for window,recs in windows.items():
        sc=scan_queries([s for _,s in recs],str(prefix),rules,threads)
        batch_groups.append(dict(group=window,decision=decide(sc,rules),scan=sc))
    batch_summary=aggregate(batch_groups)
    if ([g['decision']['status'] for g in batch_groups]!=['NO_DECISIVE_5P_SIGNAL','NO_DECISIVE_5P_SIGNAL','SUSPECTED_NONREFERENCE_5P']
        or batch_summary['status']!='INDETERMINATE' or batch_summary['must_recompute']):
        failures.append(dict(case='actual_FASTQ_ordered_batches',groups=[g['decision'] for g in batch_groups]))
    result=dict(seed=192837,rules=rules,cases=records,variable_shortening_negative=short_negative,
                repeated_reference_counts=repeat_counts,ordered_FASTQ_batch_groups=batch_groups,ordered_FASTQ_batch_summary=batch_summary,
                header_negative=header_negative,header_positive=header_positive,adapter_preprocessing=trim_call,
                mixed_batch=mixed,conflicting_layers=conflict,total_cases=len(records)+10,failures=failures,passed=not failures,
                limitations='Simulation validates implementation on modeled truth, not real kit identity or universal sensitivity. Front sequencing errors and a nonreference technical prefix are deliberately indistinguishable; no automatic processing.')
    (out/'simulation_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print('SIMULATIONS',result['total_cases'],'FAILURES',len(failures),flush=True)
    for f in failures:print('FAIL',json.dumps(f),flush=True)
    if failures:raise RuntimeError('Known-truth simulations failed; real data gate CLOSED')
    return result

if __name__=='__main__':
    simulate(sys.argv[1],json.loads(Path(sys.argv[2]).read_text()),int(sys.argv[3]) if len(sys.argv)>3 else 4)
