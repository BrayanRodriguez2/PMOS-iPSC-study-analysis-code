#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Release file: 09_XIST_allele_specific_expression/08_heterogeneity_HEL363.sbatch
# Produces: dispersion (Cochran chi-square / df) of the minor-allele fraction among X SNPs of XCI-subject genes for HEL363.2 and the reference lines (calls 08_heterogeneity_HEL363.py).
# Run: sbatch 09_XIST_allele_specific_expression/08_heterogeneity_HEL363.sbatch   (after 05_ase_analysis.sbatch; source config/config.sh; mkdir -p logs)
# ---------------------------------------------------------------------------
#SBATCH --job-name=ase_het363
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_PARTITION
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=logs/%x_%j.out
: "${PROJECT_DIR:?Set PROJECT_DIR and CODE_DIR first: source config/config.sh}"; : "${CODE_DIR:?}"
set -eo pipefail
A="${PROJECT_DIR}/PRS/XIST_ASE"; R="$A/results"; mkdir -p "$R/tables"
eval "${CONDA_SETUP:-true}"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate rnaseq
python "$CODE_DIR/09_XIST_allele_specific_expression/08_heterogeneity_HEL363.py" --snp-level "$R/internal/snp_level_counts.tsv.gz" --tables-dir "$R/tables"
