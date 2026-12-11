"""Audit natural MG parents against the complete eligible discovery set."""
import argparse
import bisect
import csv
import gzip
import io
import json
from pathlib import Path
import tarfile
from collections import defaultdict

import numpy as np
import pyBigWig
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data/intermediate/conservation'
ARCHIVE = ROOT / 'data/intermediate/greatlakes_archive/2026-12-01/glia_analysis.tar'
FOCUS = {'retina_peak_044687': 'MG_P1', 'retina_peak_054663': 'MG_P47'}
METRICS = (
    'minimum_pairwise_logFC', 'observed_specificity_log2_ratio', 'primary_logFC',
    'primary_FDR', 'muller_mean_cpm', 'primary_minimum_donor_logFC',
    'minimum_glial_lodo_logFC', 'maximum_glial_lodo_FDR',
)
WEIGHTS = np.array([.25,.20,.15,.10,.10,.075,.075,.05])


def load_scored():
    eligible = []
    tested = 0
    with tarfile.open(ARCHIVE) as archive:
        with gzip.GzipFile(fileobj=archive.extractfile('candidate_ranking/all_scored_regions.tsv.gz')) as member:
            for row in csv.DictReader(io.TextIOWrapper(member), delimiter='\t'):
                tested += 1
                if row['eligible'] == 'True':
                    eligible.append(row)
    return eligible, tested


def project(path, queries):
    """Find overlapping chain blocks for query windows, indexed by chromosome."""
    by_chrom = defaultdict(list)
    for key, (chrom, start, end) in queries.items():
        by_chrom[chrom].append((start, end, key))
    index = {}
    for chrom, values in by_chrom.items():
        values.sort()
        index[chrom] = (values, [x[0] for x in values], list(np.maximum.accumulate([x[1] for x in values])))
    hits = defaultdict(dict)
    with gzip.open(path, 'rt') as handle:
        for line in handle:
            if not line.strip():
                continue
            parts = line.split()
            if parts[0] == 'chain':
                _, _, chrom, _, orientation, begin, end, query, size, strand, qbegin, _, chain = parts
                if orientation != '+':
                    raise ValueError('Unexpected source chain strand')
                begin, end, size, qbegin = map(int, (begin, end, size, qbegin))
                active = index.get(chrom)
                if active is not None:
                    values, starts, running_ends = active
                    scan_start = bisect.bisect_right(running_ends, begin)
                    scan_end = bisect.bisect_left(starts, end)
                    if scan_start >= scan_end:
                        active = None
                continue
            if active is None:
                continue
            width = int(parts[0])
            left = bisect.bisect_right(running_ends, begin, scan_start, scan_end)
            right = bisect.bisect_left(starts, begin+width, left, scan_end)
            for start, end, key in values[left:right]:
                low, high = max(begin,start), min(begin+width,end)
                if low < high:
                    x,y = qbegin + low-begin, qbegin + high-begin
                    if strand == '-':
                        x,y = size-y, size-x
                    record = hits[key].setdefault(chain,(query,strand,[]))
                    record[2].append((low,high,x,y))
            if len(parts) == 3:
                begin += width + int(parts[1])
                qbegin += width + int(parts[2])
    return hits


def span(record):
    chrom, _, blocks = record
    return chrom,min(b[2] for b in blocks),max(b[3] for b in blocks)


def mouse_metrics(rows):
    intervals = {r['peak_id']:(r['chrom'],int(r['start']),int(r['end'])) for r in rows}
    hits = project(DATA/'hg38ToMm39.over.chain.gz', intervals)
    print('Finished hg38 to mm39', flush=True)
    unique = {k:next(iter(v.values())) for k,v in hits.items() if len(v)==1}
    selected = {k:record for k,record in unique.items()
                if sum(b-a for a,b,_,_ in record[2])>=400}
    spans = {k:span(r) for k,r in selected.items()}
    hits10 = project(DATA/'mm39ToMm10.over.chain.gz', spans)
    usable = {}
    for key, records in hits10.items():
        if len(records)!=1:
            continue
        record = next(iter(records.values()))
        if record[1]=='+' and len(record[2])==1 and record[2][0][:2]==spans[key][1:]:
            usable[key] = span(record)
    print('Mouse intervals',len(usable),flush=True)
    paths = sorted(DATA.glob('*.bw'))
    assert len(paths)==13
    handles = {p.stem:pyBigWig.open(str(p)) for p in paths}
    try:
        sizes = handles['Muller_glia'].chroms()
        assert sizes['chr1']==195471971
        output = {}
        for key, (chrom,start,end) in sorted(usable.items(),key=lambda x:x[1]):
            if chrom not in sizes or end > sizes[chrom]:
                continue
            means = {name:(handle.stats(chrom,start,end,type='sum',exact=True)[0] or 0)/(end-start)
                     for name,handle in handles.items()}
            mg = means.pop('Muller_glia')
            off = max(means,key=means.get)
            top = means[off]
            output[key] = dict(mouse_mm10=f'{chrom}:{start}-{end}',mouse_aligned_bp=sum(b-a for a,b,_,_ in selected[key][2]),
                               mouse_mg_RPKM=mg,mouse_top_off_RPKM=top,mouse_top_off_type=off,
                               mouse_mg_over_top_off=mg/top if top>0 else None)
        return output
    finally:
        for h in handles.values():
            h.close()


def assess(rows, tested, mouse, dest):
    ids=np.array([r['peak_id'] for r in rows])
    ranks=np.array([int(r['candidate_rank']) for r in rows])
    original_top=ranks<=1000
    raw=np.array([[float(r[x]) for x in METRICS] for r in rows])
    raw[:,[3,7]]=-np.log10(np.maximum(raw[:,[3,7]],1e-300))
    pct=(rankdata(raw,axis=0)-1)/(len(rows)-1)
    original=pct@WEIGHTS
    np.testing.assert_allclose(original,[float(r['ranking_score']) for r in rows],atol=5e-10,rtol=0)
    scenarios={
      'original':original,'MG_accessibility':pct[:,4],'worst_pairwise_effect':pct[:,0],
      'observed_specificity':pct[:,1],
      'accessibility_plus_specificity':.50*pct[:,4]+.25*pct[:,0]+.25*pct[:,1],
      'donor_robustness':(pct[:,5]+pct[:,6]+pct[:,7])/3,
    }
    pair_fdr=[c for c in rows[0] if c.endswith('_FDR') and c.replace('_FDR','_logFC') in rows[0]
              and '_without_' not in c and c!='primary_FDR']
    assert len(pair_fdr)==12
    scenarios['atlas_worst_pairwise_FDR']=-np.array([max(float(r[c]) for c in pair_fdr) for r in rows])
    rng=np.random.default_rng(42)
    weights=WEIGHTS*rng.uniform(.5,1.5,size=(2000,8))
    weights/=weights.sum(axis=1,keepdims=True)
    out_rows=[]
    annotated={}
    for idx,r in enumerate(rows):
        record={'parent_rank':int(r['candidate_rank']), 'peak_id':r['peak_id'], 'chrom':r['chrom'],
                'start':int(r['start']),'end':int(r['end']), 'nearest_gene':r['nearest_gene'],
                'original_score':float(r['ranking_score']),**{k:float(r[k]) for k in METRICS}}
        record.update(mouse.get(r['peak_id'],{}))
        out_rows.append(record)
        annotated[r['peak_id']]=record
    for key in FOCUS:
        assert key in mouse
    np.testing.assert_allclose([mouse[k]['mouse_mg_RPKM'] for k in FOCUS],[215.5227,0],atol=.001)
    mapped=[r for r in out_rows if 'mouse_mg_RPKM' in r]
    summaries={}
    for key,name in FOCUS.items():
      i=int(np.flatnonzero(ids==key)[0])
      f=annotated[key]
      score_ranks={}
      for caption,v in scenarios.items():
        ahead=(v>v[i])|((v==v[i])&(ranks<ranks[i]))
        score_ranks[caption]={'among_all_eligible':1+int(ahead.sum()),'among_top1000':1+int((ahead&original_top).sum())}
      trials=np.concatenate([1+(pct@block.T>(pct[i]@block.T)).sum(axis=0)
                             for block in np.array_split(weights,20)])
      human_keys=('muller_mean_cpm','observed_specificity_log2_ratio','minimum_pairwise_logFC')
      cross_keys=human_keys+('mouse_mg_RPKM','mouse_mg_over_top_off')
      def dominates(r,keys):
        return all(r.get(k) is not None and f.get(k) is not None and r[k]>=f[k] for k in keys) and any(r[k]>f[k] for k in keys)
      dominates_human=[r for r in out_rows if dominates(r,human_keys)]
      dominates_cross=[r for r in mapped if dominates(r,cross_keys)]
      sm={**f,'scenario_ranks':score_ranks,'weight_trials_5_50_95_rank':np.quantile(trials,[.05,.5,.95]).tolist(),
          'weight_trials_top1000_fraction':float(np.mean(trials<=1000)),
          'human_dominating_top1000':sum(r['parent_rank']<=1000 for r in dominates_human),
          'human_dominating_below_cutoff':sum(r['parent_rank']>1000 for r in dominates_human),
          'cross_species_dominating':len(dominates_cross),
          'cross_species_candidates':sorted(dominates_cross,key=lambda r:r['parent_rank'])[:12],
          'mouse_strength_rank_all_mapped':1+sum(r['mouse_mg_RPKM']>f['mouse_mg_RPKM'] for r in mapped)}
      summaries[name]=sm
    report={'tested':tested,'eligible':len(rows),'mapped':len(mapped),
      'top1000_mapped':sum(r['parent_rank']<=1000 for r in mapped),
      'mapped_mouse_mg_positive':sum(r['mouse_mg_RPKM']>0 for r in mapped),
      'mapping_rule':'Single hg38→mm39 chain with ≥400 aligned human bases, then single complete ungapped mm39→mm10 remap. No sequence-identity or reciprocal-liftover check for the expanded set.',
      'mouse_rule':'Mean published mouse retinal ATAC RPKM over mapped interval. Missing signal within the BigWig interval counts as zero. Specificity is MG divided by the largest off-target mean when denominator is positive.',
      'weight_rule':'2,000 independent uniform multipliers from 0.5 to 1.5 on the original weights followed by renormalization. Not a statistical confidence interval.',
      'parents':summaries}
    dest.mkdir(parents=True,exist_ok=True)
    (dest/'pilot_candidate_robustness.json').write_text(json.dumps(report,indent=2)+'\n')
    fieldnames=list(dict.fromkeys(k for row in out_rows for k in row))
    with (dest/'eligible_parent_comparison.tsv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fieldnames,delimiter='\t')
        writer.writeheader()
        writer.writerows(sorted(out_rows,key=lambda r:r['parent_rank']))
    print(json.dumps({'tested':tested,'eligible':len(rows),'mapped':len(mapped),
      'parents':{k:{n:v for n,v in s.items() if n!='cross_species_candidates'} for k,s in summaries.items()}},indent=2))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    rows,total=load_scored()
    assess(rows,total,mouse_metrics(rows),args.output)


if __name__=='__main__':
    main()
