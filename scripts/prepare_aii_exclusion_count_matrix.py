"""Recount AII consensus-peak overlaps before and after a marker sensitivity filter."""
import argparse
import bisect
import csv
import gzip
import io
import json
from collections import Counter
from pathlib import Path
import shutil
import tarfile

from build_phase3_pseudobulks import DONORS, load_blacklist, load_sizes, overlaps
from count_phase3_consensus_peaks import load_peaks


def recount(raw, assignments, flagged, sizes, blacklist, peaks, n_peaks):
    before = {d: [0] * n_peaks for d in DONORS}
    removed = {d: [0] * n_peaks for d in DONORS}
    canonical = Counter()
    retained = Counter()
    removed_fragments = Counter()
    with gzip.open(raw, "rt") as fragments:
        for line in fragments:
            if line.startswith("#"):
                continue
            chrom, lo, hi, barcode, support = line.rstrip("\n").split("\t")
            item = assignments.get(barcode)
            if item is None or chrom not in sizes:
                continue
            start, end = int(lo), int(hi)
            if start < 0 or end <= start or end > sizes[chrom] or int(support) < 1:
                continue
            canonical[barcode] += 1
            if overlaps(blacklist, chrom, start, end):
                continue
            donor = item["donor"]
            retained[donor] += 1
            is_flagged = barcode in flagged
            if is_flagged:
                removed_fragments[donor] += 1
            starts, ends, indices = peaks.get(chrom, ((), (), ()))
            index = bisect.bisect_right(ends, start)
            while index < len(starts) and starts[index] < end:
                peak_idx = indices[index]
                before[donor][peak_idx] += 1
                if is_flagged:
                    removed[donor][peak_idx] += 1
                index += 1
    for barcode, row in assignments.items():
        if canonical[barcode] != int(row["canonical_fragment_records"]):
            raise ValueError("Canonical fragment totals did not match the published-label barcode audit")
    return before, removed, retained, removed_fragments


def make_matrix(args):
    args.out.mkdir(parents=True, exist_ok=False)
    with tarfile.open(args.archive) as archive:
        bed = args.out / "consensus_peaks.bed"
        with archive.extractfile("consensus_peaks/retina_consensus_peaks.bed") as src, bed.open("wb") as dst:
            shutil.copyfileobj(src, dst)
        peaks, ordered = load_peaks(bed)
        with gzip.GzipFile(fileobj=archive.extractfile("audit/AII_amacrine/cell_assignments.tsv.gz")) as zipped:
            assignments = {r["bare_barcode"]: r for r in csv.DictReader(io.TextIOWrapper(zipped), delimiter="\t")}
        flags = [r for r in json.loads(args.markers.read_text()) if r["label"] == "AII_amacrine" and r["triple"]]
        flagged = {r["barcode"] for r in flags}
        if len(flags) != 38 or len(flagged) != 38 or len(assignments) != 419:
            raise ValueError("Unexpected AII barcode set")
        for item in flags:
            row = assignments[item["barcode"]]
            if item["key"] != row["rna_prefix"] + "_" + row["bare_barcode"] or item["donor"] != row["donor"]:
                raise ValueError("Flagged nucleus does not match archived donor assignment")
        before, removed, retained, removed_fragments = recount(
            args.fragments, assignments, flagged, load_sizes(args.chrom_sizes),
            load_blacklist(args.blacklist), peaks, len(ordered)
        )
        for donor in DONORS:
            member = f"counts/AII_amacrine__{donor}/count_summary.json"
            if retained[donor] != json.load(archive.extractfile(member))["fragment_records"]:
                raise ValueError(f"Baseline retained fragment mismatch for {donor}")
        destination = args.out / "counts_aii_marker_excluded.tsv.gz"
        with gzip.GzipFile(fileobj=archive.extractfile("count_matrix/retina_consensus_peak_counts.tsv.gz")) as zipped, \
             gzip.open(destination.with_suffix(".gz.part"), "wt", compresslevel=1) as handle:
            reader = csv.reader(io.TextIOWrapper(zipped), delimiter="\t")
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            header = next(reader)
            writer.writerow(header)
            columns = {d: header.index(f"AII_amacrine__{d}") for d in DONORS}
            n_rows = 0
            for i, row in enumerate(reader):
                chrom, start, end, peak_id = ordered[i]
                if row[:4] != [peak_id, chrom, str(start), str(end)]:
                    raise ValueError("Consensus peak order differs from original count matrix")
                for donor, col in columns.items():
                    if int(row[col]) != before[donor][i]:
                        raise ValueError(f"Recount does not match archived baseline at {peak_id}, {donor}")
                    row[col] = str(before[donor][i] - removed[donor][i])
                writer.writerow(row)
                n_rows += 1
            if n_rows != len(ordered):
                raise ValueError("Count matrix row count mismatch")
        destination.with_suffix(".gz.part").replace(destination)
    summary = {
        "flag": "Detection of all three RNA markers RLBP1, GLUL and SLC1A3 in the matched AII group",
        "n_peaks": n_rows,
        "n_samples": len(header) - 4,
        "baseline_aii_counts_exactly_reproduced": True,
        "donors": {
            d: {
                "excluded_nuclei": sum(r["donor"] == d for r in flags),
                "retained_nuclei": sum(r["donor"] == d for r in assignments.values()) - sum(r["donor"] == d for r in flags),
                "excluded_fragment_records_after_blacklist": removed_fragments[d],
                "original_fragment_records_after_blacklist": retained[d],
                "excluded_peak_overlaps": sum(removed[d]),
            }
            for d in DONORS
        },
    }
    (args.out / "matrix_qc.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "markers", "fragments", "chrom-sizes", "blacklist", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    make_matrix(parser.parse_args())
