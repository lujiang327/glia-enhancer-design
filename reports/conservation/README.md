# Human–mouse conservation of MG_P1 and MG_P47

**November 23, 2026. MG_P1 is the stronger first candidate for the mouse reporter pilot.** Its human parent is extensively conserved, the corresponding mouse locus shows a strong Müller glia (MG) ATAC signal, and several matched motif sequences have TFs detectable in adult mouse MG. MG_P47 offers a useful comparison if the pilot can accommodate a second candidate with strong human MG enrichment and limited evidence of conservation in mouse.

| Measure | MG_P1 | MG_P47 |
|---|---:|---:|
| Natural human parent | retina_peak_044687, distal near MTIF3 | retina_peak_054663, intronic in KIF26A |
| hg38, BED coordinates | chr13:27504892–27505392 | chr14:104157010–104157510 |
| mm39 orthologous span, BED | chr5:146930720–146931205 (+) | chr12:112129185–112129592 (+) |
| mm10 span used for mouse ATAC, BED | chr5:146993910–146994395 | chr12:112162751–112163158 |
| Aligned human bases | **482/500 (96.4%)** | **401/500 (80.2%)** |
| Identity among aligned bases | **436/482 (90.5%)** | **279/401 (69.6%)** |
| Exact matches as fraction of the 500-bp parent | 87.2% | 55.8% |
| Mean hg38 100-way phyloP / phastCons | **5.266 / 0.941** | **−0.148 / 0.122** |
| Human MG ATAC mean (IPM/base) | 0.03361 | 0.03204 |
| Human MG / strongest off-target | 5.30× vs microglia | 4.87× vs microglia |
| Mouse MG ATAC mean (RPKM) | **215.52** | **0.00** |
| Strongest mouse off-target (RPKM) | ON cone bipolar, 6.78 | Rods, 7.35 |
| Mouse MG / strongest off-target | **31.80×** | **0.00×** |
| Prioritized motif evidence | Exact aligned SOX9-, LHX2- and VSX2-like motif words. NFI-like sites show mixed preservation by PWM score. | LHX2-like words differ but have similar or stronger PWM scores. VSX2-like scores change in both directions. The RAX-like word spans alignment gaps. |

## Figures

1. [Sequence alignment coverage and conservation profiles](01_sequence_conservation.png)
2. [ATAC signal across all 13 retinal cell classes](02_cell_type_accessibility.png)
3. [Native-locus ATAC tracks for MG and off-targets](03_locus_tracks.png)
4. [Aligned motif words and mouse TF expression](04_motif_tf_compatibility.png)

## Methods and data

**Sequence.** The two exact 500-bp human parent windows came from the project library and were cross-checked against its parent sequence table. UCSC hg38→mm39 chain blocks supplied the aligned coordinates. Both loci had one overlapping forward chain, and the independently downloaded reverse chain recovered the same human–mouse base pairs for all reported aligned bases. Identity divides exact nucleotide matches by aligned bases. The mm39 span is the envelope of the aligned blocks, so gaps can change the span length. The mm39→mm10 chain converted each mouse span in one ungapped block. Both conservation tracks had scores for all 500 human bases. phyloP and phastCons summarize the UCSC 100-way vertebrate alignment and answer a broader evolutionary question than pairwise identity. [UCSC assemblies and chain files](https://hgdownload.soe.ucsc.edu/downloads.html) · [UCSC 100-way conservation track](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=cons100way)

**Accessibility.** The human values come from the project's four-donor GSE196235 pooled hg38 tracks (100-bp insertion-density bins). Mouse values come from the 13 published GSE276923 cell-class pseudobulk BigWigs (mm10, RPKM) from four adult mice aged 2.5 or 5 months. For each cell class, we averaged the published per-base signal over the 500-bp human parent or the mouse mapped span. The mouse result is stable when restricted to aligned bases: 31.62× MG enrichment for P1 and zero published MG signal for P47. P47 has explicit zero values at all 407 positions in the mouse MG BigWig. Human IPM/base and mouse RPKM are different units, so ratios describe enrichment within each species. This is a track-based comparison without a new mouse donor-level test or an across-species test. [Human GSE196235](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196235) · [Mouse GSE276923](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276923) · [Mouse assembly and track metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8509014)

**Motifs and TFs.** The project FIMO scans reported 398 P1 and 631 P47 hits at nominal per-hit p < 10⁻⁴, including redundant matrices, overlapping hits and both strands. We focused on prespecified retinal MG TFs (NFI, SOX8/9, LHX2, PAX6, VSX2, RAX). For each hit we tested whether its whole motif word mapped contiguously and compared the same PWM on the two sequences in motif orientation using uniform background and a small pseudocount (0.0001 per base). This is a site-by-site comparison, so it can miss motif turnover elsewhere in the orthologous interval. Shared motifs can match multiple TFs. Score changes are descriptive and carry no new p-value.

The adult mouse expression analysis used UCSC's Mouse Retina Cell Atlas expression rows and published labels. It included 241,354 cells at explicitly annotated ages of at least eight weeks, including **7,440 MG cells**. In MG, Lhx2, Sox9 and Vsx2 were detected in **78%, 69% and 66%** of cells, respectively. Nfia/Nfib/Nfix were detected in **88%/83%/77%** and Rax in **78%**. Vsx2 was also detected in **69%** of bipolar cells. Detection is an expression value greater than zero in this integrated matrix. It depends on sampling and sequencing depth, and the released major-class labels lack a separate astrocyte group. Published adult mouse work provides functional support for NFI in MG, while neither these RNA measurements nor motif predictions establish binding or activity at either candidate locus. [Mouse Retina Cell Atlas](https://doi.org/10.1016/j.isci.2024.109916) · [UCSC expression dataset](https://retina.cells.ucsc.edu/?ds=retina/mrca/rna/full) · [Hoang et al., mouse MG NFI evidence](https://pmc.ncbi.nlm.nih.gov/articles/PMC7899183/) · [Adult mouse MG SOX8/9 evidence](https://pmc.ncbi.nlm.nih.gov/articles/PMC13723407/)

## Implications for the mouse AAV pilot

Prioritize the **natural human P1 parent** if there is only one slot. Its native chromatin and motif evidence make it the better test of transfer to mouse MG. The natural human P47 parent is informative as a second test of whether a human MG-enriched fragment can drive a reporter in mouse despite a quiet endogenous counterpart. It has plausible TF compatibility, so it should be treated as a candidate with an uncertain outcome. For both candidates, the mouse endogenous locus has its own genomic context, while the AAV reporter tests a human fragment next to a minimal promoter. Measure MG and off-target reporter expression before drawing specificity conclusions.

The draft library contains one gain design and one loss control for each parent. The mapping, conservation scores and endogenous ATAC values refer to the **original human genomic loci**. The model scores of the edited sequences were computed in the human MG model in native sequence context. The edited sequences have no separate endogenous mouse locus or demonstrated mouse activity.

## Data and reproduction

- [Full candidate summary](candidate_summary.tsv), [aligned chain blocks including the reciprocal mapping](chain_blocks.json), and [cell-class signal](cell_type_accessibility.tsv).
- [Prioritized motif sites](prioritized_motif_sites.tsv) and [mouse TF expression by cell class](mouse_tf_expression.tsv). Coordinate columns use 0-based, half-open intervals.
- Local asset locations are recorded in [source assets](source_assets.tsv). From the repository root, run `MPLCONFIGDIR=/tmp/mg-conservation-mpl .venv/bin/python scripts/evaluate_pilot_conservation.py` and then `MPLCONFIGDIR=/tmp/mg-conservation-mpl .venv/bin/python scripts/summarize_conservation_mouse_tf.py`.
