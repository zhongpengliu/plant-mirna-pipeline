"""Bowtie1 backend: independent SAM/summary count validation, no missing-as-zero."""
import re, subprocess, tempfile, math
from pathlib import Path
from collections import Counter

def entropy(seq):
    c=Counter(seq); n=len(seq)
    return -sum((v/n)*math.log2(v/n) for v in c.values())/2 if n else 0

def parse_summary(text):
    n=re.search(r'reads processed:\s+(\d+)',text)
    m=re.search(r'reads with at least one (?:reported )?alignment:\s+(\d+)',text)
    if not n or not m:
        raise RuntimeError('Missing Bowtie summary: '+text)
    sup=re.search(r'reads with alignments suppressed due to -m:\s+(\d+)',text)
    candidates=int(m[1]);suppressed=int(sup[1]) if sup else 0
    if suppressed>candidates:raise RuntimeError('Invalid Bowtie suppression counts: '+text)
    # Bowtie1 with -m includes suppressed reads in 'at least one alignment'.
    # Independently reported SAM alignments must equal candidates - suppressed.
    return {'processed':int(n[1]),'mapped_candidates':candidates,'mapped':candidates-suppressed,'multimapped_suppressed':suppressed}

def sam_counts(lines):
    mapped={}; seen=set()
    for line in lines:
        if not line.strip() or line.startswith('@'):continue
        f=line.rstrip().split('\t')
        if len(f)<11:raise RuntimeError('Invalid SAM')
        qid=f[0];seen.add(qid)
        if int(f[1])&4:continue
        if qid in mapped:raise RuntimeError('Multiple SAM mappings for unique query')
        mapped[qid]=(f[2],int(f[3]),bool(int(f[1])&16))
    return mapped,seen

def map_queries(queries,index,threads=4):
    if not queries:return {},{'processed':0,'mapped':0,'multimapped_suppressed':0,'sam_mapped':0,'verified':True}
    with tempfile.TemporaryDirectory(prefix='unified_alignment_') as td:
        fq=Path(td)/'queries.fq'
        with fq.open('w') as h:
            for qid,s in queries:
                h.write('@'+str(qid)+'\n'+s+'\n+\n'+'I'*len(s)+'\n')
        sam=Path(td)/'out.sam'
        cmd=['bowtie','-q','-v','0','-m','1','-p',str(threads),'-S','-x',str(index),str(fq)]
        with sam.open('w') as out:
            p=subprocess.run(cmd,stdout=out,stderr=subprocess.PIPE,universal_newlines=True)
        if p.returncode:raise RuntimeError('Bowtie failed: '+p.stderr)
        summary=parse_summary(p.stderr)
        with sam.open() as h:mapped,seen=sam_counts(h)
        if summary['processed']!=len(queries) or summary['mapped']!=len(mapped):
            raise RuntimeError('Bowtie summary/SAM mismatch '+str((summary,len(queries),len(mapped))))
        summary.update(sam_mapped=len(mapped),verified=True,command=cmd[:-1]+['<query.fastq>'])
        return mapped,summary

def scan_queries(seqs,index,rules,threads=4):
    L=rules['query_length'];K=rules['max_offset']
    length_ok=[(str(i),s) for i,s in enumerate(seqs) if len(s)>=L+K]
    usable=[(i,s) for i,s in length_ok if entropy(s[:L+K])>=rules['low_complexity_entropy'] and set(s[:L+K])<=set('ACGT')]
    rows=[];maps=[]
    for k in range(K+1):
        hits,counts=map_queries([(i,s[k:k+L]) for i,s in usable],index,threads)
        maps.append(hits)
        rows.append(dict(offset=k,n=len(usable),hits=len(hits),rate=len(hits)/len(usable) if usable else 0,counts=counts))
    terminal,tc=map_queries([(i,s[-L:]) for i,s in usable],index,threads)
    pairs=[]
    for k in range(1,K):
        rescued=set(maps[k])-set(maps[0]);both=rescued & set(maps[k+1])
        agree=0
        for q in both:
            a=maps[k][q];c=maps[k+1][q]
            if a[0]==c[0] and a[2]==c[2] and c[1]-a[1]==(-1 if a[2] else 1):agree+=1
        pairs.append(dict(offset=k,rescued=len(rescued),paired=len(both),coordinate_agreement=agree/len(both) if both else 0))
    return dict(n_total=len(seqs),length_eligible=len(length_ok),n_eligible=len(usable),
                eligible_fraction=len(usable)/len(seqs) if seqs else 0,
                excluded_low_complexity_or_N=len(length_ok)-len(usable),rows=rows,coordinate_pairs=pairs,
                terminal_control=dict(rate=len(terminal)/len(usable) if usable else 0,counts=tc),
                denominators_identical=len({r['n'] for r in rows})<=1,query_length=L)
