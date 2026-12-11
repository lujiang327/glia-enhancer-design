#!/usr/bin/env python3
"""Summarize indexed UCSC MRCA expression rows and plot motif TF evidence."""
import json
import struct
import zlib
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

DATA = Path('data/intermediate/conservation')
OUT = Path('reports/conservation')
GENES = ['Nfia','Nfib','Nfix','Sox8','Sox9','Lhx2','Pax6','Vsx2','Rax',
         'Glul','Rlbp1','Crx','Rho']
# Restrict to explicitly at least 8 weeks old. Exclude W4_W12 bin.
AGES = {'W8','W9','W11','W12','P56','P90','P180','M4'}


def main():
    config = json.loads((DATA/'mrca_full_dataset.json').read_text())
    index = json.loads((DATA/'mrca_full_exprMatrix.json').read_text())
    meta = pd.read_csv(DATA/'mrca_full_meta.tsv', sep='\t',
                       usecols=['cellId','age','majorclass','celltype','sampleid'])
    assert len(meta) == config['sampleCount'] and meta.cellId.is_unique
    assert config['matrixArrType'] == 'Float32'
    adult = meta.age.isin(AGES).to_numpy()
    classes = sorted(meta.loc[adult, 'majorclass'].unique())
    masks = {group: adult & meta.majorclass.eq(group).to_numpy() for group in classes}
    rows = []
    for gene in GENES:
        record = (DATA/f'mrca_gene_{gene}.bin').read_bytes()
        assert len(record) == index[gene][1]
        decoded = zlib.decompress(record)
        name_len, = struct.unpack_from('<H', decoded)
        assert decoded[2:2+name_len].decode() == gene
        values = np.frombuffer(decoded, dtype='<f4', offset=2+name_len)
        assert len(values) == len(meta) and np.isfinite(values).all()
        assert (values >= 0).all()
        for group, mask in masks.items():
            expr = values[mask]
            rows.append(dict(gene=gene, cell_class=group, n_cells=len(expr),
                             n_sample_labels=meta.loc[mask,'sampleid'].nunique(),
                             fraction_detected=float(np.mean(expr>0)),
                             mean_atlas_expression=float(np.mean(expr))))
    result = pd.DataFrame(rows)
    mat = result.pivot(index='gene',columns='cell_class',values='fraction_detected')
    assert mat.loc['Glul','MG'] > mat.loc['Glul','Rod']
    assert mat.loc['Rlbp1','MG'] > mat.loc['Rlbp1','Rod']
    assert mat.loc['Rho','Rod'] > mat.loc['Rho','MG']
    result.to_csv(OUT/'mouse_tf_expression.tsv',sep='\t',index=False)
    (OUT/'mouse_rna_provenance.json').write_text(json.dumps(dict(
        atlas='UCSC Mouse Retina Cell Atlas all-cells expression matrix',
        url='https://retina.cells.ucsc.edu/retina/mrca/rna/full/',
        matrix_index='exprMatrix.json', metadata='meta.tsv', gene_float_format='binary little-endian float32',
        cells_in_source=len(meta), explicit_adult_ages=sorted(AGES), cells_in_adult_subset=int(adult.sum()),
        MG_cells=int(masks['MG'].sum()), MG_source_sample_labels=sorted(meta.loc[masks['MG'],'sampleid'].unique()),
        expression_detection='atlas expression value >0; descriptive, not differential expression',
        controls='Glul and Rlbp1 MG > Rod; Rho Rod > MG'),indent=2)+'\n')
    sites = pd.read_csv(OUT/'prioritized_motif_sites.tsv',sep='\t')
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13,5.3),layout='constrained',
                                     gridspec_kw={'width_ratios':[1,2]})
    families = {'NFIA':'NFI','NFIB':'NFI','NFIX':'NFI','SOX8':'SOX8/9','SOX9':'SOX8/9',
                'LHX2':'LHX2','PAX6':'PAX6','VSX2':'VSX2','RAX':'RAX'}
    sites['family'] = sites.TF.map(families)
    for i,(k,sub) in enumerate(sites.groupby('candidate',sort=False)):
        ax1.axhline(i,c='#e5ebed',lw=1)
        for family,color in zip(dict.fromkeys(families.values()),plt.cm.tab10.colors):
            g=sub[sub.family==family].copy()
            if g.empty:continue
            group=g.groupby(['parent_start','parent_end'],as_index=False)['exact_motif_word'].max()
            x=(group.parent_start+group.parent_end)/2
            y=np.full(len(x),i+(list(dict.fromkeys(families.values())).index(family)-2)*.09)
            ax1.scatter(x,y,c=[color],marker='o',s=44,zorder=3,label=family if i==0 or family not in set(sites.loc[sites.candidate=='MG_P1','family']) else None)
            keep=group.exact_motif_word
            ax1.scatter(x[keep],y[keep],facecolors='white',edgecolors=[color],s=18,zorder=4)
    ax1.set(xlim=(0,500),ylim=(-.45,1.70),yticks=[0,1],yticklabels=['MG_P1','MG_P47'],
            xlabel='Position in human parent (bp)',title='Human motif hits and exact mouse matches')
    ax1.invert_yaxis()
    ax1.legend(frameon=False,ncol=3,fontsize=8,loc='lower left',title='Open center = exact aligned word')
    flags=['MG','BC','AC','RGC','HC','Rod','Cone','Microglia','RPE']
    ordered=mat.loc[GENES,flags]
    im=ax2.imshow(ordered,aspect='auto',vmin=0,vmax=1,cmap='Blues')
    ax2.set(yticks=range(len(GENES)),yticklabels=GENES,xticks=range(len(flags)),xticklabels=flags,
            title='Expression detected in adult mouse retinal cells')
    ax2.tick_params(axis='x',rotation=35)
    for i,row in enumerate(ordered.to_numpy()):
        for j,value in enumerate(row):
            ax2.text(j,i,f'{100*value:.0f}%',ha='center',va='center',
                     color='white' if value>.55 else '#17232d',fontsize=8)
    ax2.axhline(8.5,color='#435464',lw=1.2)
    fig.colorbar(im,ax=ax2,label='Fraction of cells with expression > 0')
    for ext in ('png','svg'):
        fig.savefig(OUT/f'04_motif_tf_compatibility.{ext}',dpi=180)
    plt.close(fig)


if __name__ == '__main__':
    main()
