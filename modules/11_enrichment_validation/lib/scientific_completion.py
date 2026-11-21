#!/usr/bin/env python3
"""Contracted functional enrichment and transparent evidence-only validation priority.
No expression anti-correlation or arbitrary composite scoring is inferred.
"""
import csv, hashlib, json, math, os, sys
from collections import defaultdict
from pathlib import Path


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''): h.update(b)
    return h.hexdigest()


def table(path):
    with Path(path).open(newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))


def write(path,fields,rows):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fields,delimiter='\t',lineterminator='\n',extrasaction='ignore')
        w.writeheader();w.writerows(rows)


def normalized_genome(path):
    """Contig identity insensitive only to wrapping, whitespace and softmask case."""
    out={};current=None;h=None
    with Path(path).open('rb') as f:
        for line in f:
            if line.startswith(b'>'):
                if current is not None:out[current]=h.hexdigest()
                current=line[1:].split()[0].decode();h=hashlib.sha256()
                if current in out:raise ValueError('duplicate genome contig '+current)
            else:
                if h is None:raise ValueError('sequence before FASTA header')
                h.update(b''.join(line.split()).upper())
    if current is not None:out[current]=h.hexdigest()
    return out


def cds_records(path,selected):
    out=defaultdict(set)
    with Path(path).open() as f:
        for line in f:
            if line.startswith('#'):continue
            c=line.rstrip('\n').split('\t')
            if len(c)!=9 or c[2]!='CDS':continue
            attrs=dict(x.split('=',1) for x in c[8].split(';') if '=' in x)
            for parent in attrs.get('Parent','').split(','):
                if parent in selected:out[parent].add((c[0],int(c[3]),int(c[4]),c[6],c[7]))
    return dict(out)


def hyper_sf(k,N,K,n):
    """Exact upper tail, with valid hypergeometric support and log-sum-exp."""
    if not (0<=K<=N and 0<=n<=N):raise ValueError('invalid hypergeometric margins')
    low=max(0,n-(N-K));top=min(K,n)
    if k<=low:return 1.0
    if k>top:return 0.0
    def lc(a,b):return math.lgamma(a+1)-math.lgamma(b+1)-math.lgamma(a-b+1)
    logs=[lc(K,i)+lc(N-K,n-i)-lc(N,n) for i in range(k,top+1)]
    m=max(logs)
    return min(1.0,math.exp(m)*sum(math.exp(x-m) for x in logs))


def bh(p):
    order=sorted(range(len(p)),key=lambda i:p[i]);q=[1.0]*len(p);prev=1.0
    for rank,i in reversed(list(enumerate(order,1))):
        prev=min(prev,p[i]*len(p)/rank);q[i]=prev
    return q


def ora(foreground,targetable,terms,names,min_size=3):
    """Family = every term with >=min_size genes in targetable universe, including zero-hit terms.
    Targetable (not genome-wide) background is fixed across GO namespaces and KEGG.
    Unannotated targetable genes remain in N, explicitly reported in coverage.tsv.
    """
    fg=set(foreground)&targetable;rows=[]
    for term,genes in sorted(terms.items()):
        genes=genes&targetable
        if len(genes)<min_size:continue
        hits=genes&fg
        rows.append(dict(term_id=term,term_name=names.get(term,''),foreground_hits=len(hits),foreground_size=len(fg),term_size_in_universe=len(genes),universe_size=len(targetable),pvalue=hyper_sf(len(hits),len(targetable),len(genes),len(fg)),genes=';'.join(sorted(hits))))
    for r,q in zip(rows,bh([r['pvalue'] for r in rows])):r['padj_BH']=q
    return sorted(rows,key=lambda r:(r['padj_BH'],r['pvalue'],r['term_id']))


def priority(predictions,cleavages):
    """One row per differential miRNA/gene/comparison; comparison-specific degradome only.
    P1 cat0/1 cleavage in compared conditions; P2 cat2/3; P3 multi-tool prediction; P4 prediction-only.
    This is a declared evidence group, NOT an experimental validation or calibrated score.
    """
    by=defaultdict(list)
    for r in predictions:by[(r['feature_id'],r['gene_id'] or r['transcript_id'])].append(r)
    dg=defaultdict(list)
    for r in cleavages:
        if r.get('within_compared_conditions')!='YES':continue
        if r.get('direction') not in {'UP','DOWN'}:continue
        dg[(r['feature_id'],r['gene_id'] or r['transcript_id'])].append(r)
    out=[]
    for (feature,gene),rows in sorted(by.items()):
        tx={r['transcript_id'] for r in rows}
        # No cleavage transfer to a different transcript or a different mature sequence.
        seqs={r.get('sequence','') for r in rows}
        support=[r for r in dg.get((feature,gene),[]) if r['transcript_id'] in tx and r.get('mature_sequence') in seqs]
        cats=[int(r['category']) for r in support]
        multi=max(int(r.get('n_tools') or 1) for r in rows)>=2
        rank=1 if cats and min(cats)<=1 else 2 if cats else 3 if multi else 4
        out.append(dict(comparison=rows[0]['comparison'],feature_id=feature,gene_id=gene,priority_group='P%s'%rank,
            evidence_basis={1:'within_comparison_cat0_1',2:'within_comparison_cat2_3',3:'multi_tool_prediction',4:'prediction_only'}[rank],
            direction=rows[0]['direction'],mirna_padj=rows[0]['padj'],mirna_log2FoldChange=rows[0]['log2FoldChange'],
            transcript_ids=';'.join(sorted(tx)),max_prediction_tools=max(int(r.get('n_tools') or 1) for r in rows),
            best_degradome_category=min(cats) if cats else '',degradome_libraries=';'.join(sorted({r['sample'] for r in support})),
            n_degradome_libraries=len({r['sample'] for r in support}),n_unique_cleavage_sites=len({(r['sample'],r['transcript_id'],r['cleavage_position']) for r in support}),
            target_expression_evidence='NOT_ASSESSED',analysis_mark='preliminary'))
    return sorted(out,key=lambda r:(r['comparison'],r['priority_group'],r['feature_id'],r['gene_id']))


def main():
    module=Path(__file__).resolve().parents[1];root=module.parents[1]
    cfgpath=module/'config/scientific_inputs.json';cfg=json.loads(cfgpath.read_text());out=module/'results/scientific'
    if out.exists() and any(out.iterdir()):raise ValueError('refuse nonempty scientific output; archive through standard mechanism before retry')
    out.mkdir(parents=True,exist_ok=True)
    paths={k:Path(v['path']) for k,v in cfg['files'].items()}
    for k,spec in cfg['files'].items():
        got=sha(spec['path'])
        if got!=spec['sha256']:raise ValueError('input hash mismatch '+k)
    print('Scientific input file hashes verified',flush=True)
    genome_a=normalized_genome(cfg['annotation_genome']);genome_b=normalized_genome(cfg['accepted_genome'])
    if genome_a!=genome_b:raise ValueError('annotation and accepted reference genome normalized contig hashes differ')
    print('Annotation and accepted genomes match after case/wrap normalization',flush=True)
    selection=table(paths['selected_transcripts']);sel={r['transcript_id'] for r in selection}
    a=cds_records(paths['annotation_gff'],sel);b=cds_records(paths['accepted_gff'],sel)
    compatible={r['gene_id'] for r in selection if a.get(r['transcript_id']) and a.get(r['transcript_id'])==b.get(r['transcript_id'])}
    excluded=[dict(r,reason='selected_CDS_coordinates_differ') for r in selection if r['gene_id'] not in compatible]
    write(out/'annotation_excluded_genes.tsv',['gene_id','transcript_id','cds_length','reason'],excluded)
    ont={r['GO']:r['Ontology'] for r in table(paths['go_names'])};names={r['GO']:r['Description'] for r in table(paths['go_names'])}
    terms={k:defaultdict(set) for k in ['GO_BP','GO_MF','GO_CC','KEGG']}
    snapshot=[];excluded_pathways=[]
    for r in table(paths['gene2go']):
        if r['GID'] not in compatible:continue
        namespace=ont.get(r['GO'])
        if namespace not in {'BP','MF','CC'}:continue
        terms['GO_'+namespace][r['GO']].add(r['GID'])
    for r in table(paths['kegg']):
        if r['GID'] not in compatible or r.get('Mapping_Status')!='mapped':continue
        if r.get('Pathway_Class') in cfg.get('kegg_excluded_classes',[]):
            excluded_pathways.append(r);continue
        term=r['Pathway'];terms['KEGG'][term].add(r['GID']);names[term]=r['Pathway_Name']
    for family,tm in terms.items():
        for term,genes in sorted(tm.items()):
            for gene in sorted(genes):snapshot.append(dict(family=family,term_id=term,gene_id=gene,term_name=names.get(term,'')))
    write(out/'TERM2GENE.tsv',['family','term_id','gene_id','term_name'],snapshot)
    write(out/'annotation_excluded_pathways.tsv',['GID','Pathway','Pathway_Name','Pathway_Class'],excluded_pathways)
    targetable=set((module/'results/universe.txt').read_text().splitlines());summary=[];coverage=[];priorities=[]
    for family,tm in terms.items():
        annotated=set().union(*tm.values()) if tm else set()
        background=annotated&targetable
        bgfile=out/'backgrounds'/(family+'.txt');bgfile.parent.mkdir(parents=True,exist_ok=True);bgfile.write_text('\n'.join(sorted(background))+'\n')
        coverage.append(dict(family=family,targetable_genes=len(targetable),annotated_targetable_genes=len(background),terms_total=len(tm)))
        for comparison in cfg['comparisons']:
            for label in ['all','UP','DOWN']:
                fg=set((module/('results/from_03/'+comparison+'/foreground_'+label+'.txt')).read_text().splitlines())
                effective_fg=fg&background
                fgfile=out/'foregrounds'/family/comparison/(label+'.txt');fgfile.parent.mkdir(parents=True,exist_ok=True);fgfile.write_text('\n'.join(sorted(effective_fg))+('\n' if effective_fg else ''))
                rows=ora(effective_fg,background,tm,names,cfg['min_term_size'])
                dest=out/'from_03'/comparison/('enrichment_'+family+'_'+label+'.tsv')
                write(dest,['term_id','term_name','foreground_hits','foreground_size','term_size_in_universe','universe_size','pvalue','padj_BH','genes'],rows)
                summary.append(dict(route='from_03',comparison=comparison,set=label,family=family,raw_foreground_genes=len(fg),foreground_genes=len(effective_fg),universe_genes=len(background),hypotheses=len(rows),significant_BH_lt_0_05=sum(r['padj_BH']<0.05 for r in rows)))
    for comparison in cfg['comparisons']:
        priorities.extend(priority(table(paths['prediction_'+comparison]),table(paths['cleavage_'+comparison])))
    write(out/'validation_priority.tsv',['comparison','feature_id','gene_id','priority_group','evidence_basis','direction','mirna_padj','mirna_log2FoldChange','transcript_ids','max_prediction_tools','best_degradome_category','degradome_libraries','n_degradome_libraries','n_unique_cleavage_sites','target_expression_evidence','analysis_mark'],priorities)
    write(out/'SUMMARY.tsv',['route','comparison','set','family','raw_foreground_genes','foreground_genes','universe_genes','hypotheses','significant_BH_lt_0_05'],summary)
    write(out/'annotation_coverage.tsv',['family','targetable_genes','annotated_targetable_genes','terms_total'],coverage)
    # All contracted source hashes must remain stable through the computation.
    for k,spec in cfg['files'].items():
        if sha(spec['path'])!=spec['sha256']:raise ValueError('source changed during run '+k)
    meta=dict(config=cfg,config_sha256=sha(cfgpath),genome_normalized_sha256=genome_a,compatible_selected_genes=len(compatible),excluded_selected_genes=len(excluded),
        statistics='one-sided exact hypergeometric; BH over every eligible term including zero hits, separately per namespace/comparison/direction; annotation-covered subset of targetable universe per family; raw targetable universe retained; min size='+str(cfg['min_term_size']),
        annotation_limitations=cfg['annotation_limitations'],
        priority_limitations='P1/P2 comparison-specific cleavage > P3 multi-tool > P4 prediction; no weighted composite score, no target-expression anticorrelation; not independent biological validation',umi='UNKNOWN',adapter='AUTO',analysis_mark='preliminary')
    (out/'sources.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2)+'\n')
    (out/'complete.done').write_text('contracted_GO_KEGG_ORA_and_evidence_priority\n')
    print('Scientific completion:',len(summary),'enrichment families; priority rows',len(priorities),'excluded annotation genes',len(excluded),flush=True)

if __name__=='__main__':main()
