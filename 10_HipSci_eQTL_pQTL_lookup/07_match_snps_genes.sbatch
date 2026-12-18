#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Release file: 10_HipSci_eQTL_pQTL_lookup/07_match_snps_genes.sbatch
# Produces: match of the 29 lead variants x candidate genes in the complete HipSci eQTL / pQTL results (direct or proxy variant, beta oriented to the risk allele, BH-FDR) (calls 07_match_snps_genes.py).
# Run: sbatch 10_HipSci_eQTL_pQTL_lookup/07_match_snps_genes.sbatch   (after 03, 05 and 06)   (source config/config.sh; mkdir -p logs)
# Variables (config/config.sh): PROJECT_DIR, CODE_DIR, CONDA_SETUP; optional HIPSCI_DIR (default ${PROJECT_DIR}/HipSci_QTL) and HIPSCI_PYLIB. Individual-level data are NOT used.
# ---------------------------------------------------------------------------
#SBATCH --job-name=hipsci_match
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_PARTITION
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --output=logs/%x_%j.out
: "${PROJECT_DIR:?Set PROJECT_DIR and CODE_DIR first: source config/config.sh}"; : "${CODE_DIR:?}"
set -eo pipefail
D="${HIPSCI_DIR:-${PROJECT_DIR}/HipSci_QTL}"; S="${CODE_DIR}/10_HipSci_eQTL_pQTL_lookup"
eval "${CONDA_SETUP:-true}"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate rnaseq
export PYTHONPATH="${HIPSCI_PYLIB:+${HIPSCI_PYLIB}:}${PYTHONPATH:-}"
python "$S/07_match_snps_genes.py" --eqtl "$D/raw/hipsci_mrna_gene_level_eqtl_genome.h5" --pqtl "$D/raw/param_protein_maxquant_peer_log_newpqtl_ensembl_gene_id_qtl_results_genome.h5" \
  --snps "$D/ref/lead_snps_29.tsv" --genes "$D/ref/candidate_genes_33.tsv" --genemap "$D/tables/h5_scan_candidate_genes.tsv" --ld "$D/ld" --out "$D/tables" --beta-allele second
