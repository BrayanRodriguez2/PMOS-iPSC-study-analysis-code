#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Release file: 09_XIST_allele_specific_expression/05_ase_analysis.sbatch
# Produces: per-line ASE summaries, tests and the figure (calls 04_ase_analysis.py).
# Run: sbatch 09_XIST_allele_specific_expression/05_ase_analysis.sbatch   (after 03_ase_counts.sbatch; source config/config.sh; mkdir -p logs)
# Extra variables (config/config.sh): XIST_NORM_COUNTS (normalised reverse-stranded counts, symbols x lines), LINE_META_TSV (line metadata: first column = line, column 'group'),
#   XCI_STATUS_TSV (optional; gene_id, gene_name, status), LOWLEVEL_LINES (optional; comma-separated iPSC lines with low-level contamination, sensitivity analysis)
# ---------------------------------------------------------------------------
#SBATCH --job-name=ase_analysis
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_PARTITION
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=logs/%x_%j.out
: "${PROJECT_DIR:?Set PROJECT_DIR and CODE_DIR first: source config/config.sh}"; : "${CODE_DIR:?}"; : "${XIST_NORM_COUNTS:?}"; : "${LINE_META_TSV:?}"
set -eo pipefail
A="${PROJECT_DIR}/PRS/XIST_ASE"; W="$A/work"; R="$A/results"; mkdir -p "$R/tables" "$R/figures" "$R/internal"
eval "${CONDA_SETUP:-true}"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate rnaseq
python "$CODE_DIR/09_XIST_allele_specific_expression/04_ase_analysis.py" --sites-dir "$W/sites" --counts-dir "$W/counts" --xist-norm "$XIST_NORM_COUNTS" --meta "$LINE_META_TSV" \
  --tables-dir "$R/tables" --internal-dir "$R/internal" --fig-dir "$R/figures" ${XCI_STATUS_TSV:+--xci-status "$XCI_STATUS_TSV"} ${LOWLEVEL_LINES:+--lowlevel-lines "$LOWLEVEL_LINES"}
