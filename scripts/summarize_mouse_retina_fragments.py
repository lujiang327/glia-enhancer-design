"""Prepare references and summarize the mouse-by-mouse whole-retina diagnostics."""
import argparse
import gzip

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyBigWig
from scipy.stats import rankdata

from audit_mouse_retina_atac import (
    AUTOSOMES, CANONICAL, DATA, OUT, SOURCE, load_masks, load_wt_peaks, merge,
    overlaps, save, write_table,
)

WORK = SOURCE.parent
MICE = {
    "GSM8509014": ("2.5 mo", "left", "SRR30632059"),
    "GSM8509015": ("2.5 mo", "left", "SRR30632058"),
    "GSM8509016": ("5 mo", "left", "SRR30632057"),
    "GSM8509017": ("5 mo", "right", "SRR30632056"),
}


def prepare():
    with pyBigWig.open(str(DATA / "Muller_glia.bw")) as bw:
        sizes = bw.chroms()
    tss = {chrom: set() for chrom in AUTOSOMES}
    with gzip.open(SOURCE / "mm10_ncbiRefSeq.txt.gz", "rt") as handle:
        for line in handle:
            _, tx, chrom, strand, start, end, *_ = line.split()
            if chrom in tss and tx.startswith("NM_"):
                tss[chrom].add(int(start) if strand == "+" else int(end)-1)
    peaks = load_wt_peaks()
    candidates = pd.read_csv(OUT / "candidate_audit.tsv", sep="\t")
    blocks = pd.read_csv(OUT / "candidate_aligned_blocks.tsv", sep="\t")
    with (WORK / "fragment_audit_reference.tsv").open("w") as f:
        for chrom in CANONICAL:
            f.write(f"chrom\t{chrom}\t{sizes[chrom]}\t{int(chrom in AUTOSOMES)}\t.\n")
            for position in sorted(tss.get(chrom, [])):
                f.write(f"tss\t{chrom}\t{position}\t0\t.\n")
            part = peaks[peaks.chrom == chrom]
            for lo, hi in merge(zip(part.start, part.end)):
                f.write(f"peak\t{chrom}\t{lo}\t{hi}\t.\n")
        for candidate in candidates.itertuples(index=False):
            chrom, span = candidate.mm10.split(":")
            lo, hi = span.split("-")
            f.write(f"locus\t{chrom}\t{lo}\t{hi}\t{candidate.candidate}\n")
        for block in blocks.itertuples(index=False):
            f.write(f"block\t{block.mouse_chrom}\t{block.start}\t{block.end}\t{block.candidate}\n")


def summarize():
    metrics, all_loci, all_hist = [], [], []
    bin_frames = {}
    runs = pd.read_csv(SOURCE / "primary_ena_runs.tsv", sep="\t").set_index("run_accession")
    for gsm, (age, eye, run) in MICE.items():
        prefix = WORK / gsm
        m = pd.read_csv(f"{prefix}.metrics.tsv", sep="\t", names=["metric", "value"]).set_index("metric").value
        hist = pd.read_csv(f"{prefix}.barcode_depth.tsv", sep="\t", names=["fragment_rows", "barcodes"])
        all_hist.append(hist.assign(mouse=gsm))
        assert (hist.fragment_rows * hist.barcodes).sum() == m.all_fragment_rows
        values = np.repeat(hist.fragment_rows.to_numpy(), hist.barcodes.to_numpy())
        tss_proxy = (m.autosomal_tss_center_cuts / 201) / (m.autosomal_tss_flank_cuts / 202)
        frip_proxy = m.autosomal_wt_mg_peak_overlap_rows / m.autosomal_rows
        metrics.append(dict(mouse=gsm, age=age, eye=eye, sra_run=run, ena_read_count=runs.loc[run, "read_count"],
                            ena_base_count=runs.loc[run, "base_count"],
                            fragment_file_status=("recovered; chr8 excluded" if gsm == "GSM8509014" else "intact"),
                            **m.to_dict(),
                            median_deposited_rows_per_barcode=np.median(values),
                            median_among_barcodes_over_1000_rows=np.median(values[values > 1000]),
                            barcodes_over_1000_rows=(values > 1000).sum(),
                            whole_retina_autosomal_nearest_tss_enrichment=tss_proxy,
                            whole_retina_fraction_in_independent_wt_mg_peaks=frip_proxy))
        loci = pd.read_csv(f"{prefix}.loci.tsv", sep="\t",
                           names=["candidate", "fragment_rows_overlapping_aligned_blocks",
                                  "fragment_ends_inside_aligned_blocks", "overlapping_barcodes"])
        bins = pd.read_csv(f"{prefix}.bins.tsv", sep="\t", names=["chrom", "start", gsm])
        bins = bins[bins.chrom != "chr8"]
        safe_rows = bins[gsm].sum()
        assert safe_rows <= m.autosomal_rows
        metrics[-1]["autosomal_rows_excluding_chr8"] = safe_rows
        loci["fragment_rows_per_million_autosomal"] = (
            1e6*loci.fragment_rows_overlapping_aligned_blocks/safe_rows)
        all_loci.append(loci.assign(mouse=gsm))
        bin_frames[gsm] = bins.set_index(["chrom", "start"])[gsm] * 1e6 / safe_rows
    loci = pd.concat(all_loci, ignore_index=True)
    write_table(pd.DataFrame(metrics), "per_mouse_whole_retina_qc")
    write_table(pd.concat(all_hist, ignore_index=True), "per_mouse_barcode_depth_histograms")
    write_table(loci, "per_mouse_candidate_whole_retina")
    bins = pd.DataFrame(bin_frames).sort_index()
    masks = load_masks()
    with pyBigWig.open(str(DATA / "Muller_glia.bw")) as bw:
        sizes = bw.chroms()
    keep = np.zeros(len(bins), dtype=bool)
    chroms, starts = bins.index.get_level_values("chrom"), bins.index.get_level_values("start")
    for chrom in AUTOSOMES:
        if chrom == "chr8":
            continue
        use = chroms == chrom
        lo = starts[use].to_numpy()
        keep[use] = (lo+10000 <= sizes[chrom]) & ~overlaps(masks[chrom], lo, lo+10000)
    valid = bins.loc[keep]
    nonzero = valid[(valid > 0).any(axis=1)]
    corr = np.corrcoef(np.log1p(nonzero), rowvar=False)
    spear = np.corrcoef(rankdata(nonzero, axis=0), rowvar=False)
    write_table(pd.DataFrame([dict(mouse_a=a, mouse_b=b, pearson_log_cpm=corr[i, j],
                                   spearman=spear[i, j], nonzero_bins=len(nonzero))
                              for i, a in enumerate(MICE) for j, b in enumerate(MICE)]),
                "per_mouse_whole_retina_correlations")
    fig, (ax, bar) = plt.subplots(1, 2, figsize=(12.5, 4.8), layout="constrained")
    im = ax.imshow(corr, cmap="YlGnBu", vmin=.8, vmax=1)
    ax.set(xticks=range(4), yticks=range(4),
           xticklabels=[gsm[-4:] for gsm in MICE], yticklabels=list(MICE),
           title="10-kb whole-retina concordance", xlabel="GEO sample suffix")
    for i in range(4):
        for j in range(4):
            ax.text(j, i, f"{corr[i, j]:.3f}", ha="center", va="center",
                    color="white" if corr[i, j] > .93 else "black")
    fig.colorbar(im, ax=ax, shrink=.8, label="Pearson on logₑ(1 + CPM)")
    for gsm, group in loci.groupby("mouse", sort=False):
        group = group.set_index("candidate").loc[["MG_P1", "MG_P47", "MG_P10", "MG_P104", "MG_P153", "MG_P98"]]
        bar.plot(group.index, group.fragment_rows_per_million_autosomal, "o-", lw=1.3, ms=5, label=gsm)
    bar.set(ylabel="Fragment rows per million autosomal rows",
            title="Whole-retina coverage at six loci")
    bar.legend(frameon=False, ncol=2, fontsize=8)
    fig.suptitle("Four mouse fragment libraries   |   Whole retina", fontsize=17, weight="bold")
    save(fig, "05_per_mouse_whole_retina")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=["prepare", "summarize"])
    args = parser.parse_args()
    (prepare if args.step == "prepare" else summarize)()
