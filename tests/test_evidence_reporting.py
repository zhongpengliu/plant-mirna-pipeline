"""Reporting does not change saved calls or require re-scanning FASTQ."""
import copy
import csv
import sys
from conftest import TREE
sys.path.insert(0, str(TREE/'modules/01b_library_structure/lib'))
from library_evidence import write_evidence


def test_saved_evidence_and_no_fabricated_adapter_counts(tmp_path):
    result={'detection':{'skip_reads':0},'samples':[
        dict(sample='s',reads_sampled=100,call='plain',call_status='called',reason='actual reason',
             scores={'plain':1.,'random_4n':.4453},superseded=[],
             evidence={'plain':{'adapter_hits':{'ACGTACGT':95},'adapter_fraction':.95}}),
        dict(sample='old',reads_sampled=100,call='plain',call_status='called',reason='old reason',
             scores={'plain':.8},evidence={'plain':{'adapter_fraction':.5}})]}
    before=copy.deepcopy(result)
    write_evidence(tmp_path,result)
    rows=list(csv.DictReader((tmp_path/'library_structure_evidence.tsv').open(),delimiter='\t'))
    assert result==before
    assert rows[0]['top_minus_second_all_scores']=='0.5547'
    assert rows[0]['adapter_probe_hit_reads']=='95' and rows[0]['adapter_probe_hit_pct_sampled']=='95.0000'
    assert rows[0]['reason']=='actual reason' and rows[0]['score_type']=='heuristic_score_not_probability'
    assert rows[1]['adapter_probe_hit_reads']=='NA' and rows[1]['top_minus_second_all_scores']=='NA'


def test_diagnostic_sequence_multiplicity_and_matching(tmp_path):
    import importlib.util
    spec=importlib.util.spec_from_file_location('diagnose_hits',TREE/'modules/01c_mirtrace/lib/diagnose_hits.py')
    diag=importlib.util.module_from_spec(spec);spec.loader.exec_module(diag)
    import mirna_reference as reference
    source=tmp_path/'trace.fa'
    source.write_text('>seq_1_x3 rnatype:not_mapped clade:fish family_id:724\nACGTACGTACGTACGTACGT\n'
                      '>seq_2_x2 rnatype:not_mapped clade:fish family_id:724\nACGTACGTACGTACGTACGT\n'
                      '>seq_3_x8 rnatype:not_mapped clade:monocots family_id:528\nTGCA\n')
    rows=diag.extract(source,['fish'],tmp_path)
    assert len(rows)==1 and rows[0]['reads']==5
    bt=tmp_path/'host.bowtie';bt.write_text('hit1\t+\tchr1\t0\tACGTACGTACGTACGTACGT\t*\t0\t\n'
                                         'hit1\t-\tchr2\t9\tACGTACGTACGTACGTACGT\t*\t0\t\n')
    refs=[reference.Reference('mirbase','test',[('plant','ACGTACGTACGTACGTACGA','MIR1','plant')],[])]
    r=diag.compare(tmp_path/'candidates.tsv',bt,tmp_path,refs)[0]
    assert r['host_status']=='exact_multiple_loci' and r['mirbase_best_substitutions']==1
    assert r['mirbase_hits_at_best']==1
