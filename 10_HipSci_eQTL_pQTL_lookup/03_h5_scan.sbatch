#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Release file: 10_HipSci_eQTL_pQTL_lookup/03_h5_scan.sbatch
# Produces: inspection of the two HipSci QTL .h5 files (read-only): structure, candidate-gene and lead-variant coverage; no association results are extracted (calls 03_h5_scan.py).
# Run: sbatch 10_HipSci_eQTL_pQTL_lookup/03_h5_scan.sbatch   (after 00_build_ref_tables.py and 01_download.sh; GTF = GENCODE annotation GTF)   (source config/config.sh; mkdir -p logs)
# Variables (config/config.sh): PROJECT_DIR, CODE_DIR, CONDA_SETUP; optional HIPSCI_DIR (default ${PROJECT_DIR}/HipSci_QTL) and HIPSCI_PYLIB. Individual-level data are NOT used.
# ---------------------------------------------------------------------------
#SBATCH --job-name=hipsci_scan
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_PARTITION
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --output=logs/%x_%j.out
: "${PROJECT_DIR:?Set PROJECT_DIR and CODE_DIR first: source config/config.sh}"; : "${CODE_DIR:?}"
set -eo pipefail
D="${HIPSCI_DIR:-${PROJECT_DIR}/HipSci_QTL}"; S="${CODE_DIR}/10_HipSci_eQTL_pQTL_lookup"
eval "${CONDA_SETUP:-true}"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate rnaseq
export PYTHONPATH="${HIPSCI_PYLIB:+${HIPSCI_PYLIB}:}${PYTHONPATH:-}"
mkdir -p "$D/tables"
python "$S/03_h5_scan.py" --eqtl "$D/raw/hipsci_mrna_gene_level_eqtl_genome.h5" --pqtl "$D/raw/param_protein_maxquant_peer_log_newpqtl_ensembl_gene_id_qtl_results_genome.h5" \
  --snps "$D/ref/lead_snps_29.tsv" --genes "$D/ref/candidate_genes_33.tsv" --gtf "${GTF:?set GTF to a GENCODE v50 (or any GENCODE) GTF}" --out "$D/tables"
