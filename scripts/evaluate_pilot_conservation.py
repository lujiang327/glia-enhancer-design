"""Compare the natural human MG_P1 and MG_P47 intervals with mouse retina."""
import gzip,json
from pathlib import Path
D=Path('data/intermediate/conservation')
loci={'MG_P1':('chr13',27504892,27505392),'MG_P47':('chr14',104157010,104157510)}
def project(path, queries, flank=0):
 hits={k:{} for k in queries}
 with gzip.open(path,'rt') as f:
  for line in f:
   p=line.split()
   if not p: continue
   if p[0]=='chain':
    _,score,c,_,tstrand,t,te,q,qn,strand,qs,qe,ident=p
    assert tstrand=='+'
    t,te,qn,qs=int(t),int(te),int(qn),int(qs)
    active=[(k,a-flank,b+flank) for k,(chrom,a,b) in queries.items() if c==chrom and t<b+flank and te>a-flank]
   elif active:
    n=int(p[0])
    for k,a,b in active:
     lo,hi=max(t,a),min(t+n,b)
     if lo<hi:
      x,y=qs+lo-t,qs+hi-t
      if strand=='-':x,y=qn-y,qn-x
      record=hits[k].setdefault(ident,dict(chrom=q,strand=strand,score=int(score),blocks=[]))
      record['blocks'].append([lo,hi,x,y])
    if len(p)==3:t+=n+int(p[1]);qs+=n+int(p[2])
 return hits

import csv
import re
from contextlib import ExitStack
import numpy as np
import pyBigWig
from Bio.Seq import Seq
from Bio import SeqIO
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

O = Path('reports/conservation')
H = Path('data/intermediate/browser_tracks/retina_hg38_review_100bp')
classes = dict(zip(
 ['MG','Astrocyte','Microglia','AII_amacrine','GABA_amacrine','Gly_amacrine','Horizontal','RGC','Cone','Rod','ON_cone_bipolar','OFF_cone_bipolar','Rod_bipolar'],
 ['Muller_glia','Astrocyte','Microglia','All_amacrine','GABA_amacrine','Gly_amacrine','Horizontal','RGC','Cones','Rods','ON_cone_bipolar','OFF_cone_bipolar','Rod_bipolar']))
peak_ids = {'MG_P1':'retina_peak_044687','MG_P47':'retina_peak_054663'}
track_types = ('phyloP100way','phastCons100way')


def write_table(name, rows):
 with (O/name).open('w') as f:
  w=csv.DictWriter(f, fieldnames=list(rows[0]),delimiter='\t')
  w.writeheader()
  w.writerows(rows)


def span(record):
 b=record['blocks']
 return record['chrom'],min(x[2] for x in b),max(x[3] for x in b)


def read_signal(handle, chrom, low, high):
 # Published sparse BigWigs omit zero-signal intervals.
 v=np.array(handle.values(chrom,low,high),dtype=float)
 assert not np.isinf(v).any() and not (v<0).any()
 return np.nan_to_num(v), int(np.isfinite(v).sum())


def main():
 O.mkdir(exist_ok=True)
 forward=project(D/'hg38ToMm39.over.chain.gz',loci)
 assert all(len(v)==1 for v in forward.values())
 records={k:next(iter(v.values())) for k,v in forward.items()}
 mm39={k:span(v) for k,v in records.items()}
 back=project(D/'mm39ToHg38.over.chain.gz',mm39)
 old=project(D/'mm39ToMm10.over.chain.gz',mm39)
 assert all(len(v)==1 for v in old.values())
 mm10={k:span(next(iter(v.values()))) for k,v in old.items()}
 for k,v in old.items():
  block=next(iter(v.values()))
  assert block['strand']=='+' and len(block['blocks'])==1
  assert block['blocks'][0][:2]==list(mm39[k][1:])
 (O/'chain_blocks.json').write_text(json.dumps(dict(hg38_to_mm39=forward,mm39_to_hg38=back,mm39_to_mm10=old),indent=2)+'\n')

 parent_fasta=Path('reports/phase5/library_draft/library_sequences.fa')
 parent_names={'parent__'+x for x in peak_ids.values()}
 seqs={r.id:str(r.seq).upper() for r in SeqIO.parse(parent_fasta,'fasta') if r.id in parent_names}
 with gzip.open('reports/phase5/motif_attribution/ranked_library_with_parent_attribution.tsv.gz','rt') as f:
  lib=[r for r in csv.DictReader(f,delimiter='\t') if r['peak_id'] in peak_ids.values()]
 with gzip.open(D.parent/'phase5_library_motifs_recovered/annotated_motif_hits.tsv.gz','rt') as f:
  hits=[r for r in csv.DictReader(f,delimiter='\t') if r['sequence_name'] in parent_names]
 focus=re.compile(r'^(NFIA|NFIB|NFIX|SOX8|SOX9|LHX2|PAX6|VSX2|RAX)(?:[_.-]|$)',re.I)
 motif_path=Path(json.loads(Path('config/phase5_library_motifs.json').read_text())['motifs'])
 matrices={}
 for part in re.split(r'^MOTIF ',motif_path.read_text(),flags=re.M)[1:]:
  lines=part.splitlines()
  info=next(i for i,x in enumerate(lines) if x.startswith('letter-probability matrix'))
  w=int(re.search(r'w=\s*(\d+)',lines[info])[1])
  pwm=np.array([[float(y) for y in x.split()] for x in lines[info+1:info+1+w]])
  matrices[lines[0].split()[0]]=np.log2((pwm+1e-4)/(1.0004*0.25))
 def score(seq,mat):
  return sum(mat[i,'ACGT'.index(b)] for i,b in enumerate(seq))

 summary=[]; motif=[]; signal=[]; profiles={}; conservation={}
 for k, (hc,a,b) in loci.items():
  m=records[k];mc,x,y=mm39[k];oc,u,v=mm10[k]
  hseq=seqs['parent__'+peak_ids[k]]
  human_row=next(r for r in lib if r['peak_id']==peak_ids[k] and r['sequence_role']=='parent')
  assert hseq==human_row['sequence'].upper() and len(hseq)==500
  md=json.loads((D/(k+'_mm39.json')).read_text())
  assert (md['chrom'],md['start'],md['end'])==(mc,x,y)
  mouse=md['dna'].upper()
  pos={}
  for i,j,s,t in m['blocks']:
   positions=range(s,t) if m['strand']=='+' else reversed(range(s,t))
   pos.update(zip(range(i,j),positions))
  def base(p):
   nuc=mouse[pos[p]-x]
   return nuc if m['strand']=='+' else str(Seq(nuc).complement())
  matches=sum(hseq[p-a]==base(p) for p in pos)
  reciprocal=set()
  for rec in back[k].values():
   if rec['chrom']!=hc:continue
   for i,j,s,t in rec['blocks']:
    pairs=zip(range(s,t),range(i,j) if rec['strand']=='+' else reversed(range(i,j)))
    reciprocal.update(p for p,q in pairs if pos.get(p)==q)
  stats={}
  for track in track_types:
   obj=json.loads((D/f'{k}_{track}.json').read_text())
   vals={p:item['value'] for item in obj[track] for p in range(max(a,item['start']),min(b,item['end']))}
   conservation[k,track]=np.array([vals.get(p,np.nan) for p in range(a,b)])
   stats[track+'_mean']=round(float(np.nanmean(conservation[k,track])),5)
   stats[track+'_bases']=len(vals)
  khits=[r for r in hits if r['peak_id']==peak_ids[k]]
  for r in khits:
   hit=focus.match(r['motif_id'])
   if not hit:continue
   start,end=int(r['sequence_start_0based']),int(r['sequence_end_0based'])
   hp=range(a+start,a+end)
   mp=[pos[p] for p in hp if p in pos]
   contiguous=len(mp)==end-start and all(abs(i-j)==1 for i,j in zip(mp,mp[1:]))
   hs=hseq[start:end]
   ms=''.join(base(p) for p in hp) if contiguous else ''
   if r['strand']=='-':
    hs=str(Seq(hs).reverse_complement())
    ms=str(Seq(ms).reverse_complement())
   assert hs==r['matched_sequence'].upper()
   mat=matrices[r['motif_id']]
   motif.append(dict(candidate=k,TF=hit[1].upper(),motif_id=r['motif_id'],parent_start=start,parent_end=end,strand=r['strand'],
      FIMO_p=r['p-value'],aligned_bp=len(mp),ortholog_contiguous=contiguous,exact_motif_word=bool(contiguous and hs==ms),
      human_pwm_bits=round(score(hs,mat),3),mouse_pwm_bits=round(score(ms,mat),3) if ms else '',
      delta_bits=round(score(ms,mat)-score(hs,mat),3) if ms else '',
      mm39_motif=(f'{mc}:{min(mp)}-{max(mp)+1}' if contiguous else '')))
  for human,mouse_name in classes.items():
   with ExitStack() as stack:
    hb=stack.enter_context(pyBigWig.open(str(H/f'{human}_pooled.IPM_per_base.100bp.bw')))
    mb=stack.enter_context(pyBigWig.open(str(D/f'{mouse_name}.bw')))
    assert mb.chroms('chr1')==195471971 # mm10
    hv,hn=read_signal(hb,hc,a,b)
    mv,mn=read_signal(mb,oc,u,v)
    # Restrict sensitivity estimate to mouse bases aligned to the human insert.
    ix=np.array(sorted(set(pos.values())))-x
    signal.append(dict(candidate=k,cell_class=human,human_mean_IPM_per_base=hv.mean(),mouse_mean_RPKM=mv.mean(),
      mouse_aligned_bases_mean_RPKM=mv[ix].mean(),human_explicit_bases=hn,mouse_explicit_bases=mn))
    profiles[k,'Human',human]=read_signal(hb,hc,a-500,b+500)[0]
    profiles[k,'Mouse',human]=read_signal(mb,oc,u-500,v+500)[0]
  row=dict(candidate=k,hg38=f'{hc}:{a}-{b}',mm39=f'{mc}:{x}-{y}',mm10=f'{oc}:{u}-{v}',strand=m['strand'],
    chain_id=next(iter(forward[k])),blocks=len(m['blocks']),aligned_bp=len(pos),coverage_pct=len(pos)/5,
    matches=matches,identity_pct=round(100*matches/len(pos),3),identical_pct_of_insert=matches/5,
    reciprocal_exact_bp=len(reciprocal),**stats,
    all_parent_fimo_hits=len(khits),gain_variants=sum(r['peak_id']==peak_ids[k] and r['sequence_role']=='gain' for r in lib),
    loss_control_variants=sum(r['peak_id']==peak_ids[k] and r['sequence_role']=='loss_control' for r in lib))
  subset=[r for r in signal if r['candidate']==k]
  for column,prefix in [('human_mean_IPM_per_base','human'),('mouse_mean_RPKM','mouse'),('mouse_aligned_bases_mean_RPKM','mouse_aligned')]:
   best=max(subset[1:],key=lambda r:r[column])
   row[prefix+'_MG_mean']=subset[0][column]
   row[prefix+'_top_offtarget']=best['cell_class']
   row[prefix+'_MG_over_top_offtarget']=subset[0][column]/best[column] if best[column]>0 else None
  summary.append(row)
 write_table('candidate_summary.tsv',summary)
 write_table('cell_type_accessibility.tsv',signal)
 write_table('prioritized_motif_sites.tsv',motif)
 print(json.dumps(summary,indent=2))
 make_figures(summary,signal,profiles,conservation,motif,records)


def make_figures(rows, signal, profiles, conservation, motifs, records):
 plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
 green='#087967'; blue='#694c96'
 fig,axes=plt.subplots(3,2,figsize=(12,7),sharex=True,layout='constrained',height_ratios=[.8,1,1])
 for c,row in enumerate(rows):
  k=row['candidate']; a=loci[k][1]
  axes[0,c].set_title(f"{k}   |   {row['coverage_pct']:.1f}% coverage, {row['identity_pct']:.1f}% identity",loc='left',weight='bold')
  axes[0,c].set(xlim=(0,500),ylim=(0,1),yticks=[])
  axes[0,c].add_patch(Rectangle((0,.24),500,.50,color='#e1e6e9'))
  for i,j,_,_ in records[k]['blocks']:
   axes[0,c].add_patch(Rectangle((i-a,.24),j-i,.50,color=green))
  for i,track in enumerate(track_types,1):
   ax=axes[i,c]
   ax.plot(np.arange(500)+.5,conservation[k,track],lw=.9,color=blue)
   ax.set_ylabel(track);ax.axhline(0,color='#88949c',lw=.6)
   if i==2:ax.set_xlabel('Position in human 500-bp parent')
 axes[1,0].sharey(axes[1,1]);axes[2,0].sharey(axes[2,1])
 for i,track in enumerate(track_types,1):
  all_values=np.concatenate([conservation[k,track] for k in loci])
  low,high=np.nanmin(all_values),np.nanmax(all_values)
  pad=.05*(high-low)
  axes[i,0].set_ylim(low-pad,high+pad)
 axes[0,0].set_ylabel('Aligned bases\n(green)')
 fig.suptitle('Human–mouse alignment and vertebrate conservation',fontsize=16,weight='bold')
 for ext in ('png','svg'):fig.savefig(O/f'01_sequence_conservation.{ext}',dpi=180)
 plt.close(fig)
 fig,axes=plt.subplots(2,2,figsize=(13,7.8),layout='constrained',sharey=True)
 labels=[s.replace('_',' ') for s in classes]
 for i,row in enumerate(rows):
  for j,(species,key,unit) in enumerate([('Human','human_mean_IPM_per_base','IPM/base'),('Mouse','mouse_mean_RPKM','RPKM')]):
   ax=axes[i,j]
   v=[r[key] for r in signal if r['candidate']==row['candidate']]
   ax.barh(range(13),v,color=[green]+['#a6b3be']*12)
   ax.set_yticks(range(13),labels)
   ax.set_xlabel(f'Mean over mapped interval ({unit})')
   ax.set_title(f"{row['candidate']}  |  {species}",loc='left',weight='bold')
 for j in range(2):
  axes[1,j].sharex(axes[0,j])
 axes[0,0].invert_yaxis()
 fig.suptitle('Retinal chromatin accessibility by cell class',fontsize=16,weight='bold')
 for ext in ('png','svg'):fig.savefig(O/f'02_cell_type_accessibility.{ext}',dpi=180)
 plt.close(fig)
 fig,axes=plt.subplots(2,2,figsize=(13,6),layout='constrained')
 colors={'MG':green,'Astrocyte':'#bc742d','Microglia':'#416e9b'}
 for i,row in enumerate(rows):
  k=row['candidate']
  for j,species in enumerate(['Human','Mouse']):
   ax=axes[i,j]; annotation= row['hg38' if j==0 else 'mm10']
   length=len(profiles[k,species,'MG'])-1000
   grid=np.arange(length+1000)+.5-500
   ax.axvspan(0,length,color='#e8eeef')
   for g in ['MG','Astrocyte','Microglia']:
    ax.step(grid,profiles[k,species,g],where='mid',label=g,color=colors[g],alpha=.9)
   off=row['mouse_top_offtarget'] if j else row['human_top_offtarget']
   if off not in colors:ax.step(grid,profiles[k,species,off],where='mid',label=off.replace('_',' '),color='#624277')
   ax.set(xlabel='bp from interval start',ylabel='IPM/base' if j==0 else 'RPKM',
          title=f'{k} | {species} ({"hg38" if j==0 else "mm10"})\n{annotation}')
   ax.legend(frameon=False,fontsize=8)
 for j in range(2):
  limit=max(ax.get_ylim()[1] for ax in axes[:,j])
  for ax in axes[:,j]:ax.set_ylim(0,limit)
 fig.suptitle('Glial accessibility at the native loci',fontsize=16,weight='bold')
 for ext in ('png','svg'):fig.savefig(O/f'03_locus_tracks.{ext}',dpi=180)
 plt.close(fig)


if __name__=='__main__':
 main()
