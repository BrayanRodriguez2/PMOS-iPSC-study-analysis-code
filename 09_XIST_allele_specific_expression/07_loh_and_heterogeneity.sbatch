#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Release file: 09_XIST_allele_specific_expression/07_loh_and_heterogeneity.sbatch
# Produces: X-position plots, expressed-allele check, autosomal LOH screen, X-dosage proxy, heterogeneity of biallelic lines and sensitivity comparison (calls 07_loh_and_heterogeneity.py).
# Run: sbatch 09_XIST_allele_specific_expression/07_loh_and_heterogeneity.sbatch   (after 05_ase_analysis.sbatch and 06_array_x_quality.sbatch; source config/config.sh; mkdir -p logs)
# Variables as in 05_ase_analysis.sbatch (XIST_NORM_COUNTS, XCI_STATUS_TSV).
# ---------------------------------------------------------------------------
#SBATCH --job-name=ase_loh
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_PARTITION
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=logs/%x_%j.out
: "${PROJECT_DIR:?Set PROJECT_DIR and CODE_DIR first: source config/config.sh}"; : "${CODE_DIR:?}"; : "${XIST_NORM_COUNTS:?}"; : "${XCI_STATUS_TSV:?}"
set -eo pipefail
A="${PROJECT_DIR}/PRS/XIST_ASE"; R="$A/results"; mkdir -p "$R/tables" "$R/figures" "$R/internal"
eval "${CONDA_SETUP:-true}"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate rnaseq
python "$CODE_DIR/09_XIST_allele_specific_expression/07_loh_and_heterogeneity.py" --snp-level "$R/internal/snp_level_counts.tsv.gz" --tables-dir "$R/tables" --fig-dir "$R/figures" --internal-dir "$R/internal" \
  --xist-norm "$XIST_NORM_COUNTS" --xci-status "$XCI_STATUS_TSV"
