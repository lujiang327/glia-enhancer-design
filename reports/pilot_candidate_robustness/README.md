# MG_P1 and MG_P47 pilot selection review

**Keep MG_P1.** It remains a strong choice when human ranking weights change and when the screen includes eligible regions below the original cutoff. For a second candidate aimed at maximizing the chance of detectable mouse Müller glia (MG) expression, review MG_P10 and MG_P253. MG_P47 is useful if the question is whether a human MG-enriched sequence can drive expression at a reporter despite weak native accessibility at its mouse counterpart.

## Human ranking sensitivity

The original analysis tested 147,359 regions. This audit retained all 21,269 that passed the original specificity and donor-consistency gates, including the 20,269 beyond the original top 1,000. The archived full scores reproduced from the saved raw metrics and original percentile weights.

| Ranking among the 21,269 eligible regions | MG_P1 | MG_P47 |
|---|---:|---:|
| Original score | 1 | 47 |
| Accessibility alone (mean human MG CPM) | 513 | 529 |
| Observed human specificity alone | 41 | 81 |
| Weakest pairwise effect alone | 124 | 234 |
| 50% accessibility, 25% observed specificity, 25% weakest pairwise effect | 1 | 2 |
| Donor robustness alone | 2 | 70 |
| Worst pairwise FDR, atlas rule | 11 | 4 |
| Median rank across 2,000 weight perturbations | 1 | 51 |
| 5th–95th percentile ranks across the perturbations | 1–2 | 15–120 |

The weight sensitivity multiplied each original weight independently by a factor sampled uniformly between 0.5 and 1.5, then renormalized. The resulting rank ranges describe the tested weights. They do not estimate statistical confidence or assay success.

No eligible region outside the top 1,000 matched or exceeded either pilot parent's combination of human MG CPM, observed human MG specificity, and weakest pairwise effect while improving at least one of those measures. No eligible region did so for P1 anywhere in the list. P1 was the sole such region for P47.

## Mouse retina comparison

12,071 eligible regions, including 634 from the original top 1,000, had usable mouse ATAC intervals after requiring a single human-to-mouse chain with at least 400 aligned human bases, then a complete ungapped remap from mm39 to mm10. This is a broad native-accessibility screen. The remaining 9,198 eligible regions could not be compared under these mapping and track requirements.

| Parent | Nearest annotated gene | Human MG CPM | Mouse MG mean ATAC (RPKM) | Mouse MG / strongest off-target | Reciprocal aligned bases |
|---|---|---:|---:|---:|---:|
| P1 | MTIF3 | 44.5 | 215.5 | 31.8× | 482/500 |
| P47 | KIF26A | 44.1 | 0.0 | 0.0× | 401/500 |
| P10 | MIR4318 | 35.0 | 254.3 | 16.9× | 476/500 |
| P80 | SLITRK2 | 26.5 | 208.0 | 49.9× | 492/500 |
| P253 | RTN4 | 44.3 | 252.4 | 26.1× | 471/500 |

The broad screen found only one interval, P453, with both greater mouse MG signal and a greater mouse MG-to-off-target ratio than P1. P453 was already within the top 1,000. It had 423 aligned human bases and weaker human metrics. No candidate with usable mouse data surpassed P1 on all three human measures and both mouse measures together. P1's mouse MG signal ranked 150th of 12,071 mapped regions.

P10 was the next-highest original human rank after P1 among candidates with at least 450 aligned bases, at least 100 mouse MG RPKM, and at least 10× mouse MG-to-off-target accessibility. These are descriptive comparison thresholds. P253 retained nearly the same absolute human MG CPM as P1 and had a strong mouse signal. The shortlist passes reciprocal coordinate checks. Base-by-base sequence identity and motif conservation for P10, P80 and P253 were outside this audit.

The mouse scores use native ATAC. Reporter output from the human sequences remains unmeasured. Nearest genes are location labels.

## Files and methods

- [Ranking and mapping summary](pilot_candidate_robustness.json)
- [All eligible regions](eligible_parent_comparison.tsv)
- [Reciprocally checked shortlist](review_shortlist.tsv)
- [Original candidate ranking](../phase3/candidate_ranking_review.md)
- [Prior sequence conservation and mouse track sources](../conservation/README.md)
- [Audit script](../../scripts/review_pilot_parent_robustness.py)
