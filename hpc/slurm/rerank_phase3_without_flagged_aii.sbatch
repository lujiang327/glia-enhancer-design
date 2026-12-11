#!/usr/bin/env bash
#SBATCH --job-name=mg_aii_sensitivity
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=04:00:00

set -euo pipefail

project_root="${SLURM_SUBMIT_DIR:?Submit from the repository root}"
run="${AII_SENSITIVITY_RUN:?Set the isolated run directory}"
runtime="${PHASE3_SCRATCH_ROOT:?Set the original Phase 3 scratch directory}/software/R-4.4.3-bioc-3.19-edger"
matrix="$run/counts_aii_marker_excluded.tsv.gz"
edger_script="${AII_EDGER_SCRIPT:-scripts/run_phase3_edger.R}"
cd "$project_root"
for file in "$matrix" "$runtime/.complete" data/raw/hg38.refGene.txt.gz; do
  [[ -s "$file" ]] || { echo "Missing input: $file" >&2; exit 1; }
done
for output in "$run/da" "$run/da_qc" "$run/ranking"; do
  [[ ! -e "$output" ]] || { echo "Output already exists: $output" >&2; exit 1; }
done

module load R/4.4.3
export R_LIBS_USER="$runtime/library"
sha256sum "$matrix" "$edger_script" scripts/rank_phase3_candidates.py config/phase3_candidate_ranking.json \
  > "$run/fit_inputs.sha256"

Rscript "$edger_script" \
  --count-matrix "$matrix" \
  --cell-types config/phase3_cell_types.tsv \
  --results-dir "$run/da" \
  --report-dir "$run/da_qc" \
  --donor-workers "${SLURM_CPUS_PER_TASK:-1}"

python3 scripts/rank_phase3_candidates.py \
  --results-dir "$run/da" \
  --count-matrix "$matrix" \
  --normalization "$run/da_qc/normalization_factors.tsv" \
  --refgene data/raw/hg38.refGene.txt.gz \
  --config config/phase3_candidate_ranking.json \
  --output-dir "$run/ranking"

(cd "$run" && sha256sum ranking/all_scored_regions.tsv.gz ranking/top_1000_candidates.tsv.gz \
  ranking/candidate_ranking_summary.json da_qc/sessionInfo.txt da_qc/differential_model_qc.json \
  da_qc/contrast_summary.tsv > ranking_outputs.sha256)
