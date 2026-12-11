"""Read-only audit of the published mouse retina tracks and natural parental loci."""
import gzip
import json
import re
import tarfile
from contextlib import ExitStack

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyBigWig
from scipy.stats import rankdata

from review_pilot_parent_robustness import DATA, ROOT, project, span

SOURCE = ROOT / "data/intermediate/mouse_atac_reliability/source"
OUT = ROOT / "reports/mouse_atac_reliability"
SEED = 276923
RANKS = [1, 47, 10, 104, 153, 98]
AUTOSOMES = [f"chr{i}" for i in range(1, 20)]
CANONICAL = AUTOSOMES + ["chrX"]
MARKERS = {
    "Muller_glia": ["Rlbp1", "Glul", "Slc1a3"],
    "Astrocyte": ["Gfap", "Aldh1l1"],
    "Microglia": ["P2ry12", "C1qa"],
    "Rods": ["Rho", "Nrl"],
    "Cones": ["Arr3", "Gnat2"],
    "ON_cone_bipolar": ["Grm6", "Trpm1"],
    "OFF_cone_bipolar": ["Grik1", "Tacr3"],
    "Rod_bipolar": ["Prkca", "Bhlhe23"],
    "GABA_amacrine": ["Gad1", "Gad2"],
    "Gly_amacrine": ["Slc6a9", "Slc6a5"],
    "All_amacrine": ["Gjd2", "Calb2"],
    "Horizontal": ["Onecut1", "Onecut2"],
    "RGC": ["Rbpms", "Pou4f1"],
}
NAMES = ["Müller glia", "Astrocyte", "Microglia", "Rod", "Cone", "ON cone bipolar",
         "OFF cone bipolar", "Rod bipolar", "GABA amacrine", "Gly amacrine",
         "All amacrine", "Horizontal", "Ganglion"]
GROUPS = ["Background", "WT MG peak summits", "All mapped eligible parents",
          "Mapped original top 1,000"]
COLORS = ["#64748b", "#007f7b", "#ac527c", "#ca681d"]


def write_table(data, name):
    data.to_csv(OUT / f"{name}.tsv", sep="\t", index=False, na_rep="NA",
                float_format="%.9g")


def save(fig, name):
    for extension in ("png", "svg"):
        fig.savefig(OUT / f"{name}.{extension}", dpi=240, bbox_inches="tight",
                    facecolor="white")
    plt.close(fig)


def merge(intervals):
    result = []
    for start, end in sorted(intervals):
        if result and start <= result[-1][1]:
            result[-1][1] = max(end, result[-1][1])
        else:
            result.append([start, end])
    return np.array(result, dtype=np.int64).reshape(-1, 2)


def overlaps(merged, starts, ends):
    left = np.searchsorted(merged[:, 1], starts, side="right")
    right = np.searchsorted(merged[:, 0], ends, side="left")
    return right > left


def load_masks():
    masks = {chrom: [] for chrom in CANONICAL}
    for filename, offset in (("mm10_gap.txt.gz", 1), ("mm10_blacklist.gz", 0)):
        with gzip.open(SOURCE / filename, "rt") as handle:
            for line in handle:
                chrom, start, end = line.split()[offset:offset + 3]
                if chrom in masks:
                    masks[chrom].append((int(start), int(end)))
    return {chrom: merge(rows) for chrom, rows in masks.items()}


def load_wt_peaks():
    cols = ["chrom", "start", "end", "peak_name", "score", "strand", "signal",
            "neglog10_p", "neglog10_q", "summit_offset"]
    with tarfile.open(SOURCE / "wt_atac_all.tar") as archive:
        with gzip.open(archive.extractfile("GSM8031895_atac_wt24.NarrowPeak.gz"), "rt") as handle:
            peaks = pd.read_csv(handle, sep="\t", names=cols)
    peaks["summit"] = peaks.start + peaks.summit_offset
    return peaks


def mean_signal(bw, chrom, start, end):
    return (bw.stats(chrom, int(start), int(end), type="sum", exact=True)[0] or 0) / (end - start)


def window_signals(handles, windows):
    windows = list(windows)
    signals = np.zeros((len(windows), len(handles)))
    for i, (chrom, start, end) in enumerate(windows):
        signals[i] = [mean_signal(bw, chrom, start, end) for bw in handles.values()]
    return signals


def summarized_signals(signal):
    mg, off = signal[:, 0], signal[:, 1:].max(axis=1)
    return mg, off, np.divide(mg, off, out=np.full(mg.size, np.nan), where=off > 0)


def marker_qc(handles, sizes):
    requested = {gene: cell for cell, genes in MARKERS.items() for gene in genes}
    transcripts = {}
    with gzip.open(SOURCE / "mm10_ncbiRefSeq.txt.gz", "rt") as handle:
        for line in handle:
            _, tx, chrom, strand, start, end, *other = line.split()
            gene = other[6]
            if gene not in requested or chrom not in CANONICAL or not tx.startswith("NM_"):
                continue
            start, end = int(start), int(end)
            rank = (end - start, tx)
            if gene not in transcripts or rank > transcripts[gene][0]:
                transcripts[gene] = (rank, chrom, start if strand == "+" else end - 1, strand)
    rows = []
    genes = list(requested)
    for gene in genes:
        (_, tx), chrom, tss, strand = transcripts[gene]
        start, end = max(0, tss - 500), min(sizes[chrom], tss + 500)
        rows.append(dict(gene=gene, expected_track=requested[gene], transcript=tx,
                         chrom=chrom, tss=tss, strand=strand, start=start, end=end))
    result = pd.DataFrame(rows)
    signal = window_signals(handles, result[["chrom", "start", "end"]].itertuples(index=False, name=None))
    for i, name in enumerate(handles):
        result[name] = signal[:, i]
    result["top_track"] = np.array(list(handles))[signal.argmax(axis=1)]
    result["expected_rank"] = [1 + np.count_nonzero(row > row[list(handles).index(track)])
                               for row, track in zip(signal, result.expected_track)]
    write_table(result, "marker_promoter_accessibility")
    log_signal = np.log10(1 + signal)
    ratio = signal / np.maximum(signal.max(axis=1, keepdims=True), np.finfo(float).tiny)
    fig, axes = plt.subplots(1, 2, figsize=(15, 10.6), layout="constrained")
    for ax, mat, title, label, cmap in zip(
        axes, [log_signal, ratio], ["Promoter accessibility", "Relative accessibility by marker"],
        ["log₁₀(1 + mean RPKM)", "Fraction of maximum across tracks"], ["viridis", "magma"]
    ):
        im = ax.imshow(mat, cmap=cmap, aspect="auto", vmin=0)
        ax.set(title=title, xticks=range(13), xticklabels=NAMES,
               yticks=range(len(genes)), yticklabels=genes)
        ax.tick_params(axis="x", labelrotation=55)
        for index, track in enumerate(result.expected_track):
            ax.add_patch(plt.Rectangle((list(handles).index(track)-.48, index-.48), .96, .96,
                                       color="white", lw=1, fill=False))
        fig.colorbar(im, ax=ax, shrink=.8, label=label)
    fig.suptitle("Mouse retinal marker promoters   |   GSE276923", fontsize=17, weight="bold")
    save(fig, "01_marker_promoters")
    return result


def cumulative_signal(bw, chrom, points):
    left, right = int(points[0]), int(points[-1])
    intervals = bw.intervals(chrom, left, right)
    if intervals is None:
        return np.zeros(len(points))
    data = np.asarray(intervals, dtype=float)
    starts = np.maximum(data[:, 0], left)
    ends = np.minimum(data[:, 1], right)
    values = data[:, 2]
    prefix = np.r_[0, np.cumsum((ends - starts) * values)]
    index = np.searchsorted(ends, points, side="right")
    cumulative = prefix[index]
    valid = index < len(values)
    cumulative[valid] += np.maximum(0, points[valid] - starts[index[valid]]) * values[index[valid]]
    return cumulative


def genome_qc(handles, sizes, masks):
    all_parts = []
    width = 10_000
    for chrom in AUTOSOMES:
        for start in range(0, sizes[chrom] - width + 1, 10_000_000):
            last = min(start + 10_000_000, sizes[chrom] // width * width)
            points = np.arange(start, last + 1, width)
            valid = ~overlaps(masks[chrom], points[:-1], points[1:])
            mat = np.column_stack([np.diff(cumulative_signal(bw, chrom, points))/width
                                   for bw in handles.values()])
            all_parts.append(mat[valid])
    values = np.maximum(np.concatenate(all_parts), 0)
    use = values[np.any(values > 0, axis=1)]
    matrices = [np.corrcoef(np.log1p(use), rowvar=False),
                np.corrcoef(rankdata(use, axis=0), rowvar=False),
                np.corrcoef(np.log1p(values), rowvar=False)]
    labels = list(handles)
    table = []
    for i, a in enumerate(labels):
        for j, b in enumerate(labels):
            table.append(dict(track_a=a, track_b=b, pearson_log_accessible=matrices[0][i, j],
                              spearman_accessible=matrices[1][i, j],
                              pearson_log_all=matrices[2][i, j]))
    write_table(pd.DataFrame(table), "genome_wide_correlations")
    fig, axes = plt.subplots(1, 2, figsize=(16.5, 7.7), layout="constrained")
    for ax, mat, title in zip(axes, matrices, ["Pearson on log-transformed signal", "Spearman on window ranks"]):
        im = ax.imshow(mat, cmap="magma", vmin=0, vmax=1)
        ax.set(title=title, xticks=range(13), xticklabels=NAMES, yticks=range(13), yticklabels=NAMES)
        ax.tick_params(axis="x", labelrotation=58)
        for i, row in enumerate(mat):
            for j, value in enumerate(row):
                ax.text(j, i, f"{value:.2f}", ha="center", va="center", fontsize=6.7,
                        color="black" if value >= .64 else "white")
    fig.colorbar(im, ax=axes, shrink=.75, label="Correlation")
    fig.suptitle(f"Genome-wide cell-type similarity   |   {len(use):,} 10-kb autosomal windows",
                 fontsize=17, weight="bold")
    save(fig, "02_genome_correlations")
    return {"eligible_autosomal_bins": len(values), "nonzero_autosomal_bins": len(use),
            "zero_in_all_autosomal_bins": len(values)-len(use)}


def cohorts(handles, sizes, masks, peaks, mapped):
    random = np.random.default_rng(SEED)
    wt = peaks[peaks.chrom.isin(AUTOSOMES)]
    wt_masks = {chrom: merge(zip(part.start, part.end)) for chrom, part in wt.groupby("chrom")}
    autosomal_sizes = np.array([sizes[chrom] for chrom in AUTOSOMES])
    allocation = random.multinomial(18000, autosomal_sizes / autosomal_sizes.sum())
    background = []
    for chrom, n in zip(AUTOSOMES, allocation):
        starts = np.unique(random.integers(0, sizes[chrom] - 500 + 1, n))
        clean = ~overlaps(masks[chrom], starts, starts+500) & ~overlaps(wt_masks[chrom], starts, starts+500)
        background.extend((chrom, start, start+500) for start in starts[clean])
    background = [background[i] for i in random.choice(len(background), 10000, replace=False)]
    # Collapse exact duplicate coordinates, then duplicate summit windows.
    peak_windows = []
    for chrom, part in wt.sort_values("signal", ascending=False).drop_duplicates(
            ["chrom", "start", "end"]).groupby("chrom"):
        starts = np.unique(part.summit.to_numpy()) - 250
        clean = (starts >= 0) & (starts+500 <= sizes[chrom]) & ~overlaps(masks[chrom], starts, starts+500)
        peak_windows.extend((chrom, x, x+500) for x in starts[clean])
    peak_windows = [peak_windows[i] for i in random.choice(len(peak_windows), min(len(peak_windows), 10000), replace=False)]
    rows = []
    for label, windows in zip(GROUPS, [background, peak_windows]):
        windows.sort()
        signal = window_signals(handles, windows)
        mg, off, ratio = summarized_signals(signal)
        table = pd.DataFrame(windows, columns=["chrom", "start", "end"])
        table = table.assign(cohort=label, mg_rpkm=mg, max_offtarget_rpkm=off, mg_ratio=ratio)
        rows.append(table)
    candidates = mapped.rename(columns={"mouse_mg_RPKM": "mg_rpkm", "mouse_top_off_RPKM": "max_offtarget_rpkm",
                                       "mouse_mg_over_top_off": "mg_ratio"})
    columns = ["chrom", "start", "end", "cohort", "mg_rpkm", "max_offtarget_rpkm", "mg_ratio"]
    for label, selection in zip(GROUPS[2:], [candidates, candidates[candidates.parent_rank <= 1000]]):
        table = selection[["mouse_mm10", "mg_rpkm", "max_offtarget_rpkm", "mg_ratio"]].copy()
        table[["chrom", "start", "end"]] = table.mouse_mm10.str.extract(r"^([^:]+):(\d+)-(\d+)$")
        rows.append(table.assign(cohort=label)[columns])
    combined = pd.concat(rows, ignore_index=True)[columns]
    write_table(combined, "distribution_windows")
    thresholds, summaries = [], []
    for label in GROUPS:
        f = combined[combined.cohort == label]
        n = len(f)
        summaries.append(dict(cohort=label, n=n, zero_mg=(f.mg_rpkm == 0).sum(),
                              off_target_zero=f.mg_ratio.isna().sum(),
                              mg_p25=f.mg_rpkm.quantile(.25), mg_median=f.mg_rpkm.median(),
                              mg_p75=f.mg_rpkm.quantile(.75), mg_p90=f.mg_rpkm.quantile(.9),
                              mg_p95=f.mg_rpkm.quantile(.95), mg_p99=f.mg_rpkm.quantile(.99),
                              ratio_median_defined=f.mg_ratio.median()))
        for a in [50, 100, 150, 200]:
            for b in [3, 5, 10, 20]:
                count = ((f.mg_rpkm >= a) & (f.mg_ratio >= b)).sum()
                thresholds.append(dict(cohort=label, n=n, mg_min_rpkm=a, mg_min_ratio=b,
                                       passed=count, percent=100*count/n,
                                       passed_mg_only=(f.mg_rpkm >= a).sum(),
                                       passed_ratio_only=(f.mg_ratio >= b).sum(),
                                       undefined_ratio=f.mg_ratio.isna().sum()))
    threshold_frame = pd.DataFrame(thresholds)
    write_table(threshold_frame, "threshold_sweep")
    write_table(pd.DataFrame(summaries), "distribution_summary")
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.6), layout="constrained")
    for label, color in zip(GROUPS, COLORS):
        f = combined[combined.cohort == label]
        xx = np.sort(np.log10(1 + f.mg_rpkm.to_numpy()))
        axes[0].step(xx, np.arange(1, xx.size+1)/xx.size, where="post", color=color, lw=2,
                     label=f"{label} ({len(f):,})", rasterized=True)
    ticks = [0, 1, 10, 100, 1000, 10000]
    axes[0].set(xticks=np.log10(1 + np.array(ticks)), xticklabels=ticks,
                xlim=(0, np.log10(10001)), xlabel="Mean MG RPKM (log-spaced)",
                ylabel="Cumulative fraction", title="Müller glia accessibility")
    axes[0].axvline(np.log10(101), ls="--", color="black", lw=1)
    axes[0].legend(loc="lower right", frameon=False)
    xpos = np.arange(len(GROUPS))
    for i, (a, b) in enumerate([(50, 5), (100, 10), (150, 10), (200, 20)]):
        f = threshold_frame[(threshold_frame.mg_min_rpkm == a) & (threshold_frame.mg_min_ratio == b)]
        axes[1].bar(xpos + (i-1.5)*.19, f.percent, width=.17, label=f"≥{a} RPKM and ≥{b}×",
                    color=["#b6c5d7", "#007f7b", "#8290aa", "#344765"][i])
    axes[1].set(xticks=xpos, xticklabels=["Background", "WT MG\npeak summits", "Mapped eligible\nparents", "Mapped original\ntop 1,000"],
                ylabel="Windows passing both cutoffs (%)", title="Sensitivity to screening cutoffs")
    axes[1].legend(frameon=False)
    fig.suptitle("Genome-wide context for the mouse accessibility screen", fontsize=17, weight="bold")
    save(fig, "03_accessibility_and_thresholds")
    return summaries



def external_peak_recovery(peaks, mapped):
    """Compare independent WT peak overlap among passing and other mapped parents."""
    mapped = mapped.copy()
    mapped[["mouse_chrom", "mouse_start", "mouse_end"]] = (
        mapped.mouse_mm10.str.extract(r"^([^:]+):(\d+)-(\d+)$"))
    mapped[["mouse_start", "mouse_end"]] = mapped[["mouse_start", "mouse_end"]].astype(int)
    peak_union = {chrom: merge(zip(part.start, part.end)) for chrom, part in peaks.groupby("chrom")}
    overlapped_bp = {}
    for index, row in mapped.iterrows():
        part = peak_union.get(row.mouse_chrom, np.empty((0, 2), dtype=int))
        left = np.searchsorted(part[:, 1], row.mouse_start, side="right")
        right = np.searchsorted(part[:, 0], row.mouse_end, side="left")
        contained = part[left:right]
        overlap = np.minimum(contained[:, 1], row.mouse_end) - np.maximum(contained[:, 0], row.mouse_start)
        overlapped_bp[index] = overlap.sum()
    mapped["wt_hull_overlap_bp"] = pd.Series(overlapped_bp)
    mapped["wt_hull_overlap_fraction"] = mapped.wt_hull_overlap_bp / (mapped.mouse_end-mapped.mouse_start)
    records = []
    for label, frame in ((GROUPS[2], mapped), (GROUPS[3], mapped[mapped.parent_rank <= 1000])):
        for rpkm in (50, 100, 150, 200):
            for ratio in (3, 5, 10, 20):
                selected = (frame.mouse_mg_RPKM >= rpkm) & (frame.mouse_mg_over_top_off >= ratio)
                for name, f in (("passing", frame[selected]), ("other", frame[~selected])):
                    any_overlap = (f.wt_hull_overlap_bp > 0).sum()
                    substantial = (f.wt_hull_overlap_fraction >= .5).sum()
                    records.append(dict(cohort=label, group=name, n=len(f), min_rpkm=rpkm, min_ratio=ratio,
                                        any_wt_overlap=any_overlap, wt_overlap_at_least_half=substantial,
                                        percent_any_wt_overlap=100*any_overlap/len(f),
                                        percent_wt_overlap_at_least_half=100*substantial/len(f)))
    write_table(pd.DataFrame(records), "threshold_external_support")


def candidate_profiles(handles, peaks, candidates):
    fig = plt.figure(figsize=(14.8, 8.2), layout="constrained")
    grid_spec = fig.add_gridspec(3, 3, height_ratios=[1, 1, .19])
    axes = []
    for i in range(6):
        shared = dict(sharex=axes[0], sharey=axes[0]) if axes else {}
        axes.append(fig.add_subplot(grid_spec[i//3, i%3], **shared))
        axes[-1].tick_params(labelbottom=i >= 3, labelleft=(i % 3 == 0))
    footer = fig.add_subplot(grid_spec[2, :])
    footer.set_axis_off()
    for ax, row in zip(axes, candidates.itertuples(index=False)):
        chrom, bounds = row.mm10.split(":")
        start, end = map(int, bounds.split("-"))
        center = (start+end)//2
        grid = center + np.arange(-1250, 1251, 25)
        relative = grid-center
        wt = peaks[(peaks.chrom == chrom) & (peaks.start < grid[-1]) & (peaks.end > grid[0])]
        peak_ranges = merge(zip(wt.start, wt.end))
        for lo, hi in peak_ranges:
            ax.axvspan(lo-center, hi-center, color="#dff2e9", zorder=0, label="_nolegend_")
        ax.axvspan(start-center, end-center, color="#e9e3f2", alpha=.75, zorder=1)
        for name, color in (("Muller_glia", "#007f7b"), (row.top_offtarget, "#a35220")):
            profile = np.diff(cumulative_signal(handles[name], chrom, grid))/25
            ax.stairs(np.maximum(profile, 0), relative, color=color, lw=1.5)
        ax.set(title=f"{row.candidate}  ·  {row.nearest_human_gene}", xlim=(relative[0], relative[-1]))
        ax.text(.97, .91, f"Top off-target: {row.top_offtarget.replace('_', ' ')}",
                transform=ax.transAxes, ha="right", fontsize=8, color="#774019")
        ax.set_yscale("symlog", linthresh=20)
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    footer.text(.5, .84, "Base pairs from mouse ortholog midpoint", ha="center", va="center")
    footer.legend(handles=[Line2D([0], [0], color="#007f7b", label="Müller glia"),
                        Line2D([0], [0], color="#a35220", label="Top off-target in mapped span"),
                        Patch(facecolor="#dff2e9", label="Released WT MG peak"),
                        Patch(facecolor="#e9e3f2", label="Mapped parent span")],
                  loc="lower center", bbox_to_anchor=(.5, -.08), ncol=4, frameon=False)
    fig.supylabel("Mean RPKM in 25-bp bins (symmetric log scale)")
    fig.suptitle("Mouse retinal accessibility around each parental region", fontsize=17, weight="bold")
    save(fig, "06_candidate_locus_profiles")


def candidate_qc(handles, peaks, mapped):
    selected = mapped.set_index("parent_rank").loc[RANKS]
    query = {rank: (row.chrom, row.start, row.end) for rank, row in selected.iterrows()}
    direct = project(DATA / "hg38ToMm39.over.chain.gz", query)
    assert all(len(direct[key]) == 1 for key in query)
    records = {key: next(iter(direct[key].values())) for key in query}
    spans = {key: span(record) for key, record in records.items()}
    backwards = project(DATA / "mm39ToHg38.over.chain.gz", spans)
    results, block_rows, overlaps_rows, signals = [], [], [], []
    for rank, row in selected.iterrows():
        gene = row.nearest_gene
        chrom, start, end = re.fullmatch(r"([^:]+):(\d+)-(\d+)", row.mouse_mm10).groups()
        start, end = int(start), int(end)
        off = list(handles)[1:]
        query_signal = window_signals(handles, [(chrom, start, end)])[0]
        signals.append(query_signal)
        np.testing.assert_allclose(query_signal[0], row.mouse_mg_RPKM, rtol=1e-6, atol=1e-8)
        np.testing.assert_allclose(query_signal[1:].max(), row.mouse_top_off_RPKM, rtol=1e-6, atol=1e-8)
        shift = start - spans[rank][1]
        assert spans[rank][2] + shift == end
        blocks = [(lo + shift, hi + shift) for _, _, lo, hi in records[rank][2]]
        reciprocal_intersections = []
        for back_chrom, _, back_blocks in backwards[rank].values():
            if back_chrom == row.chrom:
                reciprocal_intersections.extend((max(lo, row.start), min(hi, row.end))
                                                for _, _, lo, hi in back_blocks
                                                if lo < row.end and hi > row.start)
        recip = merge(reciprocal_intersections)
        reciprocal_bp = np.sum(recip[:, 1]-recip[:, 0])
        matching = peaks[(peaks.chrom == chrom) & (peaks.start < end) & (peaks.end > start)]
        intersects = []
        for peak in matching.itertuples(index=False):
            bp = sum(max(0, min(hi, peak.end)-max(lo, peak.start)) for lo, hi in blocks)
            if bp:
                overlaps_rows.append(dict(candidate=f"MG_P{rank}", mouse_chrom=chrom,
                                          peak_start=peak.start, peak_end=peak.end, peak_name=peak.peak_name,
                                          peak_summit=peak.summit, signal=peak.signal,
                                          neglog10_q=peak.neglog10_q, aligned_overlap_bp=bp))
                intersects.extend((max(lo, peak.start), min(hi, peak.end)) for lo, hi in blocks
                                  if lo < peak.end and hi > peak.start)
        wt_union = merge(intersects)
        wt_bp = np.sum(wt_union[:, 1]-wt_union[:, 0])
        mg_bw = handles["Muller_glia"]
        mg_values = np.asarray(mg_bw.values(chrom, start, end, numpy=True))
        margin = peaks[peaks.chrom == chrom]
        summit = margin.iloc[np.argmin(abs(margin.summit-(start+end)//2))]
        bp = sum(hi-lo for lo, hi in blocks)
        mg_block = sum(mean_signal(mg_bw, chrom, lo, hi)*(hi-lo) for lo, hi in blocks)/bp
        for lo, hi in sorted(blocks):
            block_rows.append(dict(candidate=f"MG_P{rank}", mouse_chrom=chrom, start=lo, end=hi))
        results.append(dict(candidate=f"MG_P{rank}", nearest_human_gene=gene,
                            hg38=f"{row.chrom}:{row.start}-{row.end}",
                            mm39="{}:{}-{}".format(*spans[rank]), mm10=row.mouse_mm10,
                            mapping_strand=records[rank][1], aligned_bp=bp, reciprocal_bp=reciprocal_bp,
                            mg_rpkm=row.mouse_mg_RPKM, mg_aligned_blocks_rpkm=mg_block,
                            mg_recorded_bases=np.isfinite(mg_values).sum(), mg_positive_bases=(mg_values>0).sum(),
                            top_offtarget=off[np.argmax(query_signal[1:])], off_target_rpkm=row.mouse_top_off_RPKM,
                            mg_ratio=row.mouse_mg_over_top_off,
                            pass_100_and_10=bool(row.mouse_mg_RPKM >= 100 and row.mouse_mg_over_top_off >= 10),
                            wt_any_aligned_peak_overlap=bool(wt_bp),
                            wt_aligned_overlap_bp=wt_bp, wt_aligned_fraction=wt_bp/bp,
                            wt_hull_peak_rows=len(matching),
                            closest_wt_summit=int(summit.summit),
                            closest_wt_summit_distance_bp=abs(int(summit.summit)-(start+end)//2),
                            wt_rep2_peak_overlap="unavailable"))
    df = pd.DataFrame(results)
    write_table(df, "candidate_audit")
    write_table(pd.DataFrame(block_rows), "candidate_aligned_blocks")
    write_table(pd.DataFrame(overlaps_rows), "candidate_wt_peak_overlaps")
    matrix = pd.DataFrame(signals, columns=handles)
    matrix.insert(0, "candidate", df.candidate)
    write_table(matrix, "candidate_all_track_values")
    fig, axes = plt.subplots(1, 2, figsize=(15, 5.6), width_ratios=[2.5, 1], layout="constrained")
    mat = np.asarray(signals)
    im = axes[0].imshow(np.log10(1+mat), cmap="viridis", aspect="auto")
    axes[0].set(xticks=range(13), xticklabels=NAMES, yticks=range(len(df)),
                yticklabels=[f"{r.candidate}  ·  {r.nearest_human_gene}" for r in df.itertuples()],
                title="Pooled atlas accessibility")
    axes[0].tick_params(axis="x", labelrotation=58)
    for i, row in enumerate(mat):
        for j, value in enumerate(row):
            axes[0].text(j, i, f"{value:.0f}" if value >= 1 else ("0" if value == 0 else "<1"),
                         ha="center", va="center", fontsize=7,
                         color="black" if np.log10(1+value) > 1.5 else "white")
    fig.colorbar(im, ax=axes[0], shrink=.78, label="log₁₀(1 + mean RPKM)")
    axes[1].barh(np.arange(len(df)), 100*df.wt_aligned_fraction, color="#007f7b")
    axes[1].set(yticks=range(len(df)), yticklabels=df.candidate, xlim=(0, 112),
                xlabel="Aligned bases overlapping WT peaks (%)",
                title="Independent WT MG peak release")
    axes[1].invert_yaxis()
    for i, row in enumerate(df.itertuples()):
        axes[1].text(100*row.wt_aligned_fraction+2, i, f"{row.wt_aligned_overlap_bp} bp",
                     va="center", fontsize=8)
    fig.suptitle("Mouse evidence at six natural parental regions", fontsize=17, weight="bold")
    save(fig, "04_candidate_external_support")
    candidate_profiles(handles, peaks, df)
    return len(df)


def main():
    OUT.mkdir(exist_ok=True, parents=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.spines.top": False,
                         "axes.spines.right": False, "font.size": 10})
    parents = pd.read_csv(ROOT / "reports/pilot_candidate_robustness/eligible_parent_comparison.tsv", sep="\t")
    mapped = parents[parents.mouse_mm10.notna()]
    peaks = load_wt_peaks()
    masks = load_masks()
    with ExitStack() as stack:
        handles = {track: stack.enter_context(pyBigWig.open(str(DATA / f"{track}.bw"))) for track in MARKERS}
        sizes = handles["Muller_glia"].chroms()
        assert all(all(bw.chroms(chrom) == sizes[chrom] for chrom in CANONICAL) for bw in handles.values())
        assert sizes["chr1"] == 195471971
        marker = marker_qc(handles, sizes)
        stats = genome_qc(handles, sizes, masks)
        cohorts(handles, sizes, masks, peaks, mapped)
        external_peak_recovery(peaks, mapped)
        stats["natural_parents_reviewed"] = candidate_qc(handles, peaks, mapped)
    stats.update(seed=SEED, marker_count=len(marker), marker_expected_top=int((marker.expected_rank == 1).sum()),
                 eligible_human=len(parents), mouse_mapped=len(mapped), wt_narrowpeak_rows=len(peaks),
                 wt_unique_peak_coordinates=len(peaks.drop_duplicates(["chrom", "start", "end"])))
    (OUT / "analysis_summary.json").write_text(json.dumps(stats, indent=2) + "\n")


if __name__ == "__main__":
    main()
