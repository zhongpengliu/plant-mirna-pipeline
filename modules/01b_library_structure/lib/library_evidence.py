"""Reporting only: render saved detector evidence without re-reading FASTQ or changing decisions."""
import csv
import json
from pathlib import Path


def write_evidence(outdir, result):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    names = sorted({k for s in result['samples'] for k in s['scores']})
    fields = ['sample', 'reads_sampled', 'sampling_skip_reads', 'sampling_scope', 'inference_basis',
              'experimental_library_metadata', 'call', 'call_status', 'reason', 'score_type',
              'top_detector', 'second_detector', 'top_minus_second_all_scores',
              'superseded', 'adapter_probe_hits', 'adapter_probe_hit_reads',
              'adapter_probe_hit_pct_sampled', *['score_' + n for n in names], 'detector_evidence_json']
    with (outdir / 'library_structure_evidence.tsv').open('w', newline='') as h:
        w = csv.DictWriter(h, fields, delimiter='\t', lineterminator='\n')
        w.writeheader()
        for s in result['samples']:
            ranked = sorted(s['scores'].items(), key=lambda x: (-x[1], x[0]))
            hits = s.get('evidence', {}).get('plain', {}).get('adapter_hits')
            count = sum(hits.values()) if isinstance(hits, dict) else None
            row = dict(sample=s['sample'], reads_sampled=s['reads_sampled'],
                       sampling_skip_reads=result.get('detection', {}).get('skip_reads', 'NA'),
                       sampling_scope='one_contiguous_window_not_multi_position',
                       inference_basis='sequence_and_read_header_heuristics',
                       experimental_library_metadata='not_collected_not_inferred',
                       call=s.get('call') or 'NA', call_status=s['call_status'], reason=s['reason'],
                       score_type='heuristic_score_not_probability', top_detector=ranked[0][0] if ranked else 'NA',
                       second_detector=ranked[1][0] if len(ranked)>1 else 'NA',
                       top_minus_second_all_scores=round(ranked[0][1]-ranked[1][1],4) if len(ranked)>1 else 'NA',
                       superseded=','.join(s.get('superseded', [])),
                       adapter_probe_hits=json.dumps(hits, sort_keys=True) if hits is not None else 'NA',
                       adapter_probe_hit_reads=count if count is not None else 'NA',
                       adapter_probe_hit_pct_sampled=f'{100*count/s["reads_sampled"]:.4f}' if count is not None and s['reads_sampled'] else 'NA',
                       detector_evidence_json=json.dumps(s.get('evidence',{}), ensure_ascii=False,sort_keys=True),
                       **{'score_'+n:s['scores'].get(n,'NA') for n in names})
            w.writerow(row)
    (outdir / 'library_structure_evidence_README.txt').write_text(
        'Scores are heuristics, not probabilities or experimentally verified library kits.\n'
        'UNKNOWN metadata remains unknown; no experimental kit declaration is added or inferred.\n'
        'Margin is top minus second across ALL enabled scores, before threshold/supersession; '
        'it is descriptive, not a replacement for the saved call/reason.\n'
        'Adapter hits are exact probe matches from saved plain-detector evidence: each sampled read '
        'counts once at its earliest matching probe (probe order resolves ties). Not Cutadapt detection rates.\n'
        'No FASTQ read was re-scanned. One contiguous sampled window, not multi-position validation. '
        'Missing historical evidence is NA, never reconstructed from rounded fractions.\n')
