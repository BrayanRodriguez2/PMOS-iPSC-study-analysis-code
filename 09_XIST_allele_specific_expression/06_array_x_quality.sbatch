#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Release file: 09_XIST_allele_specific_expression/06_array_x_quality.sbatch
# Produces: quality of the donors' array calls on the non-PAR X (BAF, LRR, GenTrain, homozygous runs) for the lines analysed (calls 06_array_x_quality.py).
# Run: sbatch 09_XIST_allele_specific_expression/06_array_x_quality.sbatch   (after 04/05; source config/config.sh; mkdir -p logs)
# Needs the Illumina GTC files (intensity/gtc), the manifest locus table (intensity/bpm_snp_map.csv) and the per-sample intensity table of the contamination diagnostic
# (SAMPLE_INTENSITY_METRICS, columns IID and chip_position). Individual-level data are NOT part of this repository.
# ---------------------------------------------------------------------------
#SBATCH --job-name=ase_xarray
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_PARTITION
#SBATCH --time=00:40:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --output=logs/%x_%j.out
: "${PROJECT_DIR:?Set PROJECT_DIR and CODE_DIR first: source config/config.sh}"; : "${CODE_DIR:?}"; : "${LINE_DONOR_MAP:?}"; : "${SAMPLE_INTENSITY_METRICS:?}"
set -eo pipefail
P="${PROJECT_DIR}/PRS"; A="$P/XIST_ASE"; W="$A/work"; R="$A/results"; mkdir -p "$R/tables" "$R/internal"
eval "${CONDA_SETUP:-true}"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate rnaseq
python "$CODE_DIR/09_XIST_allele_specific_expression/06_array_x_quality.py" --gtc-dir "$P/intensity/gtc" --snp-map "$P/intensity/bpm_snp_map.csv" --bim "$P/genotypes/plink_bin/b38.bim" \
  --metrics "$SAMPLE_INTENSITY_METRICS" --line-donor-map "$LINE_DONOR_MAP" --sites-dir "$W/sites" --snp-level "$R/internal/snp_level_counts.tsv.gz" \
  --tables-dir "$R/tables" --internal-dir "$R/internal"
