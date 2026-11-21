"""Pre-registered decisions: suspected nonreference != technical protocol != molecular UMI."""
def decide(scan,r):
    rows=scan['rows'];rates=[x['rate'] for x in rows];n=scan['n_eligible'];K=r['max_offset']
    common=dict(molecular_umi='INDETERMINATE',technical_identity='INDETERMINATE',processing_eligible=False,must_recompute=False)
    if n<r['min_group_reads'] or scan['eligible_fraction']<r['min_eligible_fraction']:
        return dict(common,status='INDETERMINATE',confidence='LOW',reason='insufficient comparable reads / complexity',candidate_offsets=[])
    pairs={p['offset']:p for p in scan['coordinate_pairs']}
    candidates=[]
    for k in range(1,K-r['plateau_width']+1):
        plateau=rates[k:k+r['plateau_width']+1]
        if (rates[k]-rates[0]>=r['min_rescue_gain'] and rates[k]-rates[k-1]>=r['min_onset_increment']
            and max(plateau)-min(plateau)<=r['max_plateau_range']
            and pairs.get(k,{}).get('coordinate_agreement',0)>=r['min_coordinate_agreement']):
            candidates.append(k)
    if len(candidates)==1:
        return dict(common,status='SUSPECTED_NONREFERENCE_5P',confidence='MEDIUM',reason='fixed-length internal onset + plateau + coordinate coherence; error/technical origin unresolved',candidate_offsets=candidates)
    if len(candidates)>1:
        return dict(common,status='INDETERMINATE',confidence='LOW',reason='multiple incompatible onset offsets',candidate_offsets=candidates)
    if rates[0]<r['min_base_mapping']:
        reason='low reference support; no decisive interior onset'
    elif max(rates)-rates[0]>=r['min_rescue_gain']:
        reason='boundary / nonplateau / coordinate-conflicting rescue; not a trimming instruction'
    else:
        return dict(common,status='NO_DECISIVE_5P_SIGNAL',confidence='MEDIUM',reason='no large coherent fixed-length onset within tested models; not proof of absence',candidate_offsets=[])
    return dict(common,status='INDETERMINATE',confidence='LOW',reason=reason,candidate_offsets=[])

def aggregate(groups):
    # Every pre-specified eligible group is retained; no best-stratum choice.
    calls=[g['decision']['status'] for g in groups]
    offsets=sorted({k for g in groups for k in g['decision']['candidate_offsets']})
    if 'SUSPECTED_NONREFERENCE_5P' in calls:
        status='INDETERMINATE';reason='one or more strata have nonreference prefix evidence; technical/error/UMI identity unresolved'
    elif 'INDETERMINATE' in calls:
        status='INDETERMINATE';reason='some pre-specified strata not identifiable'
    else:
        status='NO_DECISIVE_5P_SIGNAL';reason='no decisive signal in any tested eligible stratum; untested models remain'
    return dict(status=status,confidence='LOW' if status=='INDETERMINATE' else 'MEDIUM',reason=reason,
                heterogeneity=len(set(calls))>1,candidate_offsets=offsets,molecular_umi='INDETERMINATE',
                processing_eligible=False,must_recompute=False,
                next_step='no automatic trimming/dedup; require protocol-disambiguating sequence/quality evidence before processing contract')
