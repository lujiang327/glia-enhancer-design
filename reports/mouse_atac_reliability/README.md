# Reliability audit of mouse retinal ATAC-seq for the Müller glia screen

**December 11, 2026**

**GSE276923 supports pooled mouse Müller glia (MG) screening.** The MG track is strongest at all three selected MG marker promoters. P1 and the four shortlisted variant parents each show strong pooled MG accessibility and overlap the released independent healthy WT MG peaks across every aligned base. **MG_P47 has zero pooled MG signal and no independent WT peak overlap.** Exact MG nuclei and usable fragment counts, mouse-by-mouse MG specificity, and two-replicate confirmation of the independent peaks remain unresolved. The existing candidate-selection pipeline was left unchanged.

## 1. Publication, GEO, and track provenance

| Scope | Verified or reported | Unresolved |
|---|---|---|
| Mouse design | GEO and 4DN each contain four WT ATAC libraries, two at 2.5 months and two at 5 months. The paper reports one male and one female at each age. | Per-GSM sex assignment. The GEO overview says eight donors and the copied sample protocol mentions other ages. |
| Nuclei | Fig. S2E and Results show **27,359 ATAC nuclei** across 13 labels. Methods reports **51,220 annotated ATAC nuclei**. Fig. S2C also shows 27,359 for RNA, while RNA Methods reports 53,299. | Relationship between counts and the exact nuclei included in the pooled tracks. Fig. S1K concerns RNA and cannot establish ATAC nuclei counts. |
| QC and doublets | Methods reports Sinto fragment processing, Signac **TSS enrichment >5**, **Unique_usable_reads >1,000**, Scrublet doublet removal, Harmony following TF-IDF, and transfer of RNA cell labels. | Achieved per-cell and per-type TSS or fragment distributions, FRiP, doublet scores and removal counts, and exact final retained barcodes. |
| Intervals | Results reports **124,056** open regions across 13 mouse types and **53,899** cell-type-specific regions. S2F visualizes the latter. | A downloadable mouse peak coordinate set was not found in the audited release. S14 is an RNA marker list and S15 is a motif table. S1 sample counts are human. |
| Processed inputs | 13 mm10 pooled RPKM BigWigs, four barcoded BEDs, four tabix sidecars, raw reads and a Series Matrix with no feature rows. The 4DN fragment files match GEO by MD5. | The cell-type-by-barcode/QC table and the BigWig construction manifest, including the normalization denominator. |

The paper describes combinatorial barcoding, while GEO's processing text says CellRanger and the S2E caption says 10x. The empirical fragment calculations use the verified deposited file contents. The two 5-month 4DN donor labels are ordered differently than the corresponding GEO labels, so the audit uses GSM IDs, GEO eye metadata and file hashes. The author code, published tables and Eye Epigenomics portal did not yield final ATAC barcode assignments or an MG peak BED. [Yuan et al.](https://doi.org/10.1126/sciadv.adv9162) · [Figs. S1–S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13394472.1/sciadv.adv9162_sm.pdf) · [Tables S1–S15](https://pmc-oa-opendata.s3.amazonaws.com/PMC13394472.1/sciadv.adv9162_tables_s1_to_s15.zip) · [GSE276923](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276923) · [4DN project](https://data.4dnucleome.org/ren-lab-single-cell-epigenome-and-hic-analysis-in-human-mouse-retina) · [Eye Epigenomics mouse ATAC files](https://epigenome.wustl.edu/EyeEpigenome/data/mouse/ATAC/) · [Archived code](https://doi.org/10.5281/zenodo.21465091)

**Exact pooled MG nuclei and usable fragments are unavailable.** The barcode strings are joining keys. The normalized track does not supply the input count or the effective denominator. Resolving these quantities requires the final ATAC barcode-to-mouse/cell-type/QC table and the actual fragment filtering and BigWig generation manifest. [QC evidence table](published_qc_evidence.tsv) · [GEO-to-4DN hash crosswalk](source_inventory_4dn_matches.tsv)

## 2. Per-mouse fragments and whole-retina reproducibility

Each deposited row was counted once. Column 5 was summed separately as sequencing multiplicity. Sinto collapses duplicates, but the original command options and final post-QC filters are unknown. These barcode counts include low-depth barcodes. ENA read counts use the deposited count field and are separate from usable fragment depth. [ENA BioProject](https://www.ebi.ac.uk/ena/browser/view/PRJNA1159737) · [Sinto file format](https://timoast.github.io/sinto/basic_usage.html#create-scatac-seq-fragments-file)

| GEO sample | Age, eye | ENA read count | Fragment rows | Barcodes | Barcodes >1,000 rows | Median rows above cutoff | Pooled TSS proxy | Fraction in WT MG peaks |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| GSM8509014 | 2.5 mo, left | 167.28 M | 55,341,547* | 75,075* | 12,593* | 3,556* | 27.79* | 27.94%* |
| GSM8509015 | 2.5 mo, left | 139.86 M | 58,419,701 | 71,806 | 11,474 | 3,981 | 27.08 | 27.46% |
| GSM8509016 | 5 mo, left | 268.30 M | 36,412,641 | 73,287 | 9,165 | 3,069 | 28.17 | 30.15% |
| GSM8509017 | 5 mo, right | 421.27 M | 32,810,153 | 73,473 | 9,903 | 2,305 | 27.05 | 27.37% |

\* **GSM8509014 excludes chr8.** The GEO gzip stream is corrupt, and the 4DN copy is byte-identical. Two damaged BGZF transitions appear around chr8:124–126 Mb and the recovered stream is out of order there. Valid members were recovered into a separate file and all chr8 rows were omitted for this mouse. Its counts are partial. The other three sources passed gzip stream validation. For four-mouse comparisons, the grid and CPM denominator omit chr8 in every sample. None of the six candidate loci maps to chr8. [Recovery evidence](GSM8509014_block_recovery.json) · [Per-mouse QC](per_mouse_whole_retina_qc.tsv) · [Barcode depth histograms](per_mouse_barcode_depth_histograms.tsv)

The whole-retina **TSS proxy** is aggregate fragment-end density within ±100 bp of the nearest curated RefSeq TSS divided by density at absolute distance 1,900–2,000 bp. **WT peak fraction** counts autosomal rows overlapping the external WT MG peak union by ≥1 bp. These use different scopes and definitions from the unpublished per-nucleus Signac TSS distributions or atlas FRiP. Zero chrM rows were deposited in all four files, so the prefilter mitochondrial fraction cannot be recovered.

All four whole-retina libraries correlate at Pearson **0.960–0.976** on log-transformed 10-kb fragment-midpoint CPM and Spearman **0.918–0.951** across **214,992** nonzero shared autosomal bins after gap, blacklist and chr8 exclusions. All six loci have whole-retina fragments in all mice. P47 has the weakest coverage in every mouse, at **0.30–0.57** rows per million autosomal fragments. P1 is **1.48–2.33**, P10 **2.67–3.30**, P104 **1.47–1.79**, P153 **2.90–3.40**, and P98 **1.94–2.48** on the same scale. Those observations do not identify which rows came from MG or whether MG signal was balanced across the four mice. [Correlations](per_mouse_whole_retina_correlations.tsv) · [Locus coverage by mouse](per_mouse_candidate_whole_retina.tsv) · [Figure 5](05_per_mouse_whole_retina.png)

## 3. Pooled track quality

**Canonical markers.** We measured mean RPKM in a 1-kb TSS window of the longest curated coding RefSeq transcript for 27 markers across 13 classes. The expected class was strongest at 17/27 promoters. MG was strongest for all three MG markers: **Rlbp1** 105.8 RPKM versus 31.2 in the next class, **Glul** 255.8 versus 210.8, and **Slc1a3** 121.9 versus 31.0. Shared promoter accessibility includes Glul across multiple classes and several bipolar and amacrine markers. The published All amacrine RNA markers include Slc6a9 and Gjd2, consistent with an AII-like group. This does not measure the label purity of that ATAC group. [Marker values](marker_promoter_accessibility.tsv) · [Figure 1](01_marker_promoters.png)

**Genome-wide correlations.** The analysis used fixed 10-kb autosomal bins and exact integrated RPKM across each bin, excluding assembly gaps and blacklist. Of 227,714 eligible bins, 227,277 were nonzero in at least one pooled track. Pearson on log-transformed signal and Spearman are shown in the heatmaps. The table includes an all-eligible-bin Pearson sensitivity check. The relationships recover expected broad cell-class similarities, including rod–cone (~0.83) and GABA–glycinergic amacrine (~0.82). MG-to-astrocyte Pearson was 0.652, MG-to-Gly amacrine 0.696, and MG-to-All amacrine 0.592. These are pooled class similarities. [Correlation matrices](genome_wide_correlations.tsv) · [Figure 2](02_genome_correlations.png)

## 4. Empirical assessment of ≥100 RPKM and ≥10×

Each mean is exact integrated track signal divided by interval length, using zero at uncovered positions. The specificity ratio divides the MG mean by the largest of 12 off-target means over that same interval. Zero denominators are undefined and do not pass. The candidate calculations preserve the existing mm10 mapped-span values.

The external peak reference uses 10,000 distinct **500-bp WT MG summit windows** from the GSE236627 NarrowPeak file because a mouse atlas MG peak BED was unavailable. Controls are 10,000 sampled 500-bp autosomal windows outside the WT peak union. Both sets avoid assembly gaps and blacklists. For exact duplicate WT boundaries, the summit with the highest reported signal represents that interval before summit deduplication. Sampling seed is 276923. Candidate spans have variable mapped lengths, and human selection changes their genomic composition relative to random windows. [Distributions](distribution_summary.tsv) · [Window-level table](distribution_windows.tsv) · [Figure 3](03_accessibility_and_thresholds.png)

| Cohort | n | Median MG RPKM | 95th percentile | ≥100 RPKM | ≥10× | Both |
|---|---:|---:|---:|---:|---:|---:|
| Background outside released WT peaks | 10,000 | 0.53 | 4.37 | 0 | 17 | 0 |
| Released WT MG peak summits | 10,000 | 27.79 | 162.33 | 1,360 | 193 | 75 (0.75%) |
| Mapped eligible parents | 12,071 | 4.77 | 119.09 | 810 | 184 | 95 (0.79%) |
| Mapped original top 1,000 | 634 | 5.78 | 185.42 | 89 | 58 | 39 (6.15%) |

All **95/95** passing eligible parents and **39/39** passing original top-1,000 parents overlap a released WT MG peak across at least 50% of their mouse span. The corresponding fractions among the other mapped parents are **3,797/11,976 (31.7%)** and **214/595 (36.0%)**. Within the mapped original top 1,000, **92** pass ≥50/≥5×, **39** pass ≥100/≥10×, **26** pass ≥150/≥10×, and **9** pass ≥200/≥20×. The current threshold is useful for stringent prioritization. The 0.75% peak-reference recovery illustrates the cost in coverage. Independent MG peaks verify local accessibility without testing other cell types. Designed background controls cannot establish a genome-wide false-positive rate. Sparse off-target tracks and unequal pooled cell-type depth can affect the specificity ratio. [Threshold grid](threshold_sweep.tsv) · [External support by cutoff](threshold_external_support.tsv)

## 5. Independent healthy WT validation and six-locus review

GSE236627 describes two healthy WT biological replicate libraries of magnetically enriched Müller cells from 6-month-old retinas, profiled by bulk Omni-ATAC. This audit excludes diabetic samples and RNA. The two WT raw runs are **SRR27700308** and **SRR27700307**, with ENA read counts of 48.5 M and 58.3 M. The sole identifiable WT NarrowPeak is attached to **GSM8031895**. It contains **81,757 peak rows at 46,189 distinct boundaries**, including rows at identical boundaries with different summits. Those rows lack replicate identities. The publication describes two biological replicates and csaw differential analysis but does not establish which WT replicate or combination produced the released peak set. Independent two-replicate reproducibility awaits per-replicate peak files or new alignment and peak calling of both WT raw libraries. The authors also report possible residual photoreceptor contamination. [GSE236627](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE236627) · [WT GSM8031895](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8031895) · [WT GSM8031896](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8031896) · [Grosche et al.](https://doi.org/10.1186/s12974-024-03021-2)

| Natural parent | mm10 span (0-based, half-open) | Reciprocal aligned bp / 500 | MG RPKM | Top off-target RPKM (type) | MG fold | Aligned bp overlapping WT peaks | Interpretation |
|---|---|---:|---:|---|---:|---:|---|
| MG_P1 · MTIF3 | chr5:146993910–146994395 | 482 | 215.52 | 6.78 (ON cone bipolar) | 31.80× | 482/482 | Highest relative enrichment of the six. |
| MG_P47 · KIF26A | chr12:112162751–112163158 | 401 | 0.00 | 7.35 (rod) | 0.00× | 0/401 | All 407 pooled MG values are explicitly zero. The nearest released WT summit is 6.55 kb from the span midpoint. |
| MG_P10 · MIR4318 | chr18:25999117–25999646 | 476 | 254.29 | 15.03 (All amacrine) | 16.92× | 476/476 | Strong MG signal, with All amacrine as the top pooled off-target. |
| MG_P104 · SNX10 | chr6:51566916–51567400 | 480 | 172.01 | 7.78 (astrocyte) | 22.11× | 480/480 | High relative enrichment with independent peak coverage. |
| MG_P153 · FLT1 | chr5:147665236–147665711 | 461 | 290.56 | 22.28 (astrocyte) | 13.04× | 461/461 | Highest absolute MG signal. A released WT summit is 9 bp from the span midpoint. |
| MG_P98 · GRB10 | chr11:12257532–12258032 | 495 | 175.12 | 11.84 (astrocyte) | 14.80× | 495/495 | Highest aligned fraction of the six, with clear pooled MG signal. |

Mappings use hg38→mm39 chain blocks, a reverse mm39→hg38 check and an ungapped mm39→mm10 conversion for the published tracks. All six align on the forward strand and return 401–495 bp reciprocally. WT overlap covers the union of intersected aligned blocks, so duplicate peak records and inter-block gaps cannot double-count bases. The result describes natural mouse genomic orthologs of human parent regions. Activity of a human parent or engineered variant in an AAV reporter requires direct experimental measurement. [Six-locus table](candidate_audit.tsv) · [All 13 track values](candidate_all_track_values.tsv) · [WT peak matches](candidate_wt_peak_overlaps.tsv) · [Aligned blocks](candidate_aligned_blocks.tsv) · [Figure 4](04_candidate_external_support.png) · [Figure 6](06_candidate_locus_profiles.png)

## Reproducibility

Figures are 240-dpi PNGs and vector SVGs. Coordinates, QC measurements, raw input hashes and numerical results are saved next to this report. Inputs and logs are staged under `data/intermediate/mouse_atac_reliability`. The prior conservation audit records the BigWig and chain provenance, and the frozen parent comparison table supplies the current screen values. [Source inventory](source_inventory.tsv) · [BigWig and chain sources](../conservation/source_assets.tsv) · [Frozen human parent table](../pilot_candidate_robustness/eligible_parent_comparison.tsv)

From the repository root with dependencies and public inputs staged as in the inventory:

```bash
D=data/intermediate/mouse_atac_reliability
export MPLCONFIGDIR="$PWD/$D/matplotlib"
.venv/bin/python scripts/audit_mouse_retina_atac.py

c++ -std=c++17 -O3 scripts/audit_mouse_retina_fragments.cpp -lz -o "$D/fragment_audit"
.venv/bin/python scripts/summarize_mouse_retina_fragments.py prepare
.venv/bin/python scripts/recover_mouse_retina_bgzf.py \
  "$D/source/GSM8509014_LL_8_fragments.bed.gz" \
  "$D/GSM8509014.recovered.bed.gz" "$D/GSM8509014.recovery.json"
AUDIT_SKIP_CHROM=chr8 "$D/fragment_audit" "$D/fragment_audit_reference.tsv" \
  "$D/GSM8509014.recovered.bed.gz" "$D/GSM8509014"
for file in "$D"/source/GSM850901[567]_*_fragments.bed.gz; do
  name=${file##*/}
  gsm=${name%%_*}
  "$D/fragment_audit" "$D/fragment_audit_reference.tsv" "$file" "$D/$gsm" || break
done
.venv/bin/python scripts/summarize_mouse_retina_fragments.py summarize
```
