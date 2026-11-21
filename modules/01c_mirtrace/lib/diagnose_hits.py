#!/usr/bin/env python3
"""Local-only miRTrace diagnostic helpers. Never filter reads or infer organism of origin.
extract --fasta collapsed.fasta --clades fish rodents primates --outdir DIR
compare --candidates DIR/candidates.tsv --bowtie host.bowtie --outdir DIR
compare loads selected plant references from the same configuration as 06b.
Host Bowtie command: bowtie -f -v 1 -k 2 --best --strata HOST candidates.fa host.bowtie
End-to-end, both strands, <=1 substitution, max 2 best-stratum alignments (not exhaustive locus counts).
Plant comparison: sense, full-length equal-length mature sequences, <=2 substitutions, no gaps/shifts.
"""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
import re
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'scripts'))
import mirna_reference as reference


def fasta(path):
    name=None; seq=[]
    with Path(path).open() as h:
        for line in h:
            if line.startswith('>'):
                if name is not None:
                    yield name,''.join(seq)
                name=line[1:].strip();seq=[]
            else:
                seq.append(line.strip())
    if name is not None:
        yield name,''.join(seq)


def write_table(path,fields,rows):
    with Path(path).open('w',newline='') as h:
        w=csv.DictWriter(h,fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)


def extract(source,clades,outdir):
    outdir.mkdir(parents=True,exist_ok=True)
    by_seq={}
    for header,seq in fasta(source):
        c=re.search(r'(?:^|\s)clade:(\S+)',header)
        if not c or c[1] not in clades:
            continue
        n=re.match(r'seq_\d+_x(\d+)(?:\s|$)',header)
        family=re.search(r'(?:^|\s)family_id:(\S+)',header)
        if not n or not family:
            raise ValueError('Expected collapsed miRTrace seq_ID_xCOUNT and family_id header: '+header)
        row=by_seq.setdefault(seq,dict(sequence=seq,reads=0,clades=set(),families=set()))
        row['reads']+=int(n[1]);row['clades'].add(c[1]);row['families'].add(family[1])
    rows=[]
    for i,(seq,r) in enumerate(sorted(by_seq.items(),key=lambda x:(-x[1]['reads'],x[0])),1):
        rows.append(dict(id=f'hit{i}',sequence=seq,reads=r['reads'],clades=';'.join(sorted(r['clades'])),families=';'.join(sorted(r['families']))))
    write_table(outdir/'candidates.tsv',['id','sequence','reads','clades','families'],rows)
    (outdir/'candidates.fa').write_text(''.join(f'>{r["id"]}\n{r["sequence"]}\n' for r in rows))
    print(f'{len(rows)} unique sequences; {sum(r["reads"] for r in rows)} reads')
    return rows


def compare(candidates,bowtie,outdir,refs=None):
    refs=reference.load() if refs is None else refs
    rows=list(csv.DictReader(Path(candidates).open(),delimiter='\t'))
    host=defaultdict(list)
    with Path(bowtie).open() as h:
        for l in h:
            c=l.rstrip('\n').split('\t')
            if len(c)<7: raise ValueError('Invalid Bowtie native output')
            mism=0 if len(c)<8 or not c[7] else len(c[7].split(','))
            host[c[0]].append((mism,c[1],c[2],c[3]))
    fields=['id','sequence','reads','clades','families','host_best_mismatches','host_loci_observed_capped_2','host_status','host_example']
    for ref in refs:
        fields += [ref.db+'_best_substitutions',ref.db+'_hits_at_best',ref.db+'_example']
    grouped={}
    for ref in refs:
        grouped[ref.db]=defaultdict(list)
        for rec in ref.seqs: grouped[ref.db][len(rec[1])].append(rec)
    for r in rows:
        hits=host[r['id']];n=len(hits)
        r['host_best_mismatches']=min(h[0] for h in hits) if hits else 'NA'
        r['host_loci_observed_capped_2']=n
        r['host_status']=('exact' if min(h[0] for h in hits)==0 else 'one_mismatch')+('_multiple_loci' if n>1 else '_one_observed_locus') if n else 'no_hit_le1_substitution'
        r['host_example']=';'.join(':'.join(map(str,h[1:])) for h in hits)
        for ref in refs:
            best=3;matches=[];q=reference.dna(r['sequence'])
            for rec in grouped[ref.db][len(q)]:
                d=sum(a!=b for a,b in zip(q,rec[1]))
                if d<best: best=d;matches=[rec[0]]
                elif d==best: matches.append(rec[0])
            r[ref.db+'_best_substitutions']=best if best<=2 else 'NA'
            r[ref.db+'_hits_at_best']=len(matches) if best<=2 else 0
            r[ref.db+'_example']=';'.join(matches[:5]) if best<=2 else ''
    outdir.mkdir(parents=True,exist_ok=True)
    write_table(outdir/'candidate_validation.tsv',fields,rows)
    (outdir/'validation_parameters.txt').write_text(__doc__+'\n'+'\n'.join(reference.summary_lines(refs))+ '\nHost mapping alone cannot exclude contamination; short matches do not establish origin. Plant nonmatches are limited to the explicit mature-sequence rule, not absence from plant RNA.\n')
    for status in sorted({r['host_status'] for r in rows}):
        subset=[r for r in rows if r['host_status']==status]
        print(status,len(subset),sum(int(r['reads']) for r in subset))
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('command',choices=['extract','compare'])
    p.add_argument('--fasta',type=Path);p.add_argument('--clades',nargs='+')
    p.add_argument('--candidates',type=Path);p.add_argument('--bowtie',type=Path);p.add_argument('--outdir',type=Path,required=True)
    a=p.parse_args()
    if a.command=='extract':
        if not a.fasta or not a.clades:p.error('extract needs --fasta --clades')
        extract(a.fasta,a.clades,a.outdir)
    else:
        if not a.candidates or not a.bowtie:p.error('compare needs --candidates --bowtie')
        compare(a.candidates,a.bowtie,a.outdir)

if __name__=='__main__': main()
