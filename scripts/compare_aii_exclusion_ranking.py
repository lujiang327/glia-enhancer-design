"""Compare a donor-blocked AII sensitivity rerun with the frozen original ranking."""
import argparse
import csv
import gzip
import json
from pathlib import Path

from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "reports/phase3/candidate_ranking/top_1000_candidates.tsv.gz"
GAINS = ROOT / "reports/phase5/motif_attribution/ranked_library_with_parent_attribution.tsv.gz"
MOUSE = ROOT / "reports/pilot_candidate_robustness/eligible_parent_comparison.tsv"
FOCUS = {1, 10, 47, 98, 104, 153}


def load(path, keep=lambda row: True):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        return {r["peak_id"]: r for r in csv.DictReader(handle, delimiter="\t") if keep(r)}


def atlas_order(rows):
    first = next(iter(rows.values()))
    fdr_fields = [
        k for k in first if k.endswith("_FDR") and not k.startswith("primary_")
        and "_without_" not in k and k.replace("_FDR", "_logFC") in first
    ]
    if len(fdr_fields) != 12:
        raise ValueError("Expected twelve pairwise FDRs")
    return sorted(rows, key=lambda k: (
        max(float(rows[k][field]) for field in fdr_fields), int(rows[k]["candidate_rank"]),
    ))[:30]


def pilot_passing(gain, human, mouse):
    return (
        human is not None and human["eligible"] == "True"
        and int(human["candidate_rank"]) <= 200 and float(human["muller_mean_cpm"]) >= 30
        and float(gain["repeat_overlap_fraction"]) < .5
        and float(gain["umap_k50_parent_mean"]) >= .8
        and bool(mouse["mouse_aligned_bp"]) and int(mouse["mouse_aligned_bp"]) >= 450
        and bool(mouse["mouse_mg_RPKM"]) and float(mouse["mouse_mg_RPKM"]) >= 100
        and bool(mouse["mouse_mg_over_top_off"]) and float(mouse["mouse_mg_over_top_off"]) >= 10
    )


def main(args):
    old = load(BASE)
    new_top = load(args.ranking / "top_1000_candidates.tsv.gz")
    gains = load(GAINS, lambda r: r["sequence_role"] == "gain")
    mouse = load(MOUSE)
    keys = old.keys() | new_top.keys()
    new = load(args.ranking / "all_scored_regions.tsv.gz", lambda r: r["peak_id"] in keys)
    old_atlas = atlas_order(old)
    new_atlas = atlas_order(new_top)
    original = {key: int(row["candidate_rank"]) for key, row in old.items()}
    comparable = [k for k in old if k in new and new[k]["eligible"] == "True"]
    rho = float(spearmanr([original[k] for k in comparable],
                           [int(new[k]["candidate_rank"]) for k in comparable]).statistic)
    sort_gains = lambda keys: sorted(keys, key=lambda k: (-float(gains[k]["robust_effect_lower_bound"]), k))
    prior_gains = sort_gains(k for k, r in gains.items() if pilot_passing(r, old.get(k), mouse[k]))
    if [original[k] for k in prior_gains] != [10, 104, 153, 98, 1]:
        raise ValueError("Original shortlist did not reproduce")
    after_gains = sort_gains(k for k, r in gains.items() if pilot_passing(r, new.get(k), mouse[k]))

    def compare(key):
        before, after = old.get(key, {}), new.get(key, {})
        row = {"peak_id": key, "nearest_gene": (before or after).get("nearest_gene"),
               "original_rank": before.get("candidate_rank"), "filtered_rank": after.get("candidate_rank"),
               "filtered_eligible": after.get("eligible"),
               "original_atlas_position": old_atlas.index(key) + 1 if key in old_atlas else None,
               "filtered_atlas_position": new_atlas.index(key) + 1 if key in new_atlas else None}
        for field in ("primary_logFC", "primary_FDR", "AII_amacrine_logFC", "AII_amacrine_FDR", "muller_mean_cpm"):
            row[f"{field}_before"] = before.get(field)
            row[f"{field}_after"] = after.get(field)
        return row

    values = [compare(k) for k in old] + [compare(k) for k in new_top if k not in old]
    report = {
        "matrix_qc": json.loads(args.matrix_qc.read_text()),
        "new_ranking_qc": json.loads((args.ranking / "candidate_ranking_summary.json").read_text()),
        "top1000_overlap": len(old.keys() & new_top.keys()),
        "original_top1000_still_eligible": len(comparable),
        "original_top1000_spearman_comparable_ranks": rho,
        "atlas_top30_overlap": len(set(old_atlas) & set(new_atlas)),
        "focus": [compare(k) for k in old if original[k] in FOCUS],
        "original_gain_shortlist": [original[k] for k in prior_gains],
        "filtered_gain_shortlist_by_original_parent_id": [original[k] for k in after_gains],
        "filtered_gain_shortlist": [
            {"original_parent_id": original[k], "filtered_parent_rank": int(new[k]["candidate_rank"]),
             "predicted_min_delta_logcount": float(gains[k]["robust_effect_lower_bound"])}
            for k in after_gains
        ],
    }
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "summary.json").write_text(json.dumps(report, indent=2) + "\n")
    with (args.out / "parent_rank_changes.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(values[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(values)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("ranking", "matrix-qc", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    main(parser.parse_args())
