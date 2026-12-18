#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Release file: 10_HipSci_eQTL_pQTL_lookup/05_sign_check.sbatch
# Produces: check of the allele to which the Mirauta beta refers (sign agreement with the eQTL Catalogue HipSci 'ge' dataset; pQTL vs eQTL) (calls 05_sign_check.py).
# Run: sbatch 10_HipSci_eQTL_pQTL_lookup/05_sign_check.sbatch   (after 01_download.sh and 04_download_external.sbatch)   (source config/config.sh; mkdir -p logs)
# Variables (config/config.sh): PROJECT_DIR, CODE_DIR, CONDA_SETUP; optional HIPSCI_DIR (default ${PROJECT_DIR}/HipSci_QTL) and HIPSCI_PYLIB. Individual-level data are NOT used.
# ---------------------------------------------------------------------------
#SBATCH --job-name=hipsci_sign
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_PARTITION
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --output=logs/%x_%j.out
: "${PROJECT_DIR:?Set PROJECT_DIR and CODE_DIR first: source config/config.sh}"; : "${CODE_DIR:?}"
set -eo pipefail
D="${HIPSCI_DIR:-${PROJECT_DIR}/HipSci_QTL}"; S="${CODE_DIR}/10_HipSci_eQTL_pQTL_lookup"
eval "${CONDA_SETUP:-true}"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate rnaseq
export PYTHONPATH="${HIPSCI_PYLIB:+${HIPSCI_PYLIB}:}${PYTHONPATH:-}"
mkdir -p "$D/tables" "$D/work"
python "$S/05_sign_check.py" --eqtl "$D/raw/hipsci_mrna_gene_level_eqtl_genome.h5" --pqtl "$D/raw/param_protein_maxquant_peer_log_newpqtl_ensembl_gene_id_qtl_results_genome.h5" \
  --catalogue "$D/raw_ext/QTD000361.all.parquet" --chain "$D/raw_ext/hg19ToHg38.over.chain.gz" --out "$D/tables" --work "$D/work"
