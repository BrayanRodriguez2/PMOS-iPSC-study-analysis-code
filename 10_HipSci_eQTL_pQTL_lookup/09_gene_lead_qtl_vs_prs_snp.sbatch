#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Release file: 10_HipSci_eQTL_pQTL_lookup/09_gene_lead_qtl_vs_prs_snp.sbatch
# Produces: context table: strongest cis variant stored in the Mirauta file for each tested gene/protein and its LD with the PMOS lead variant (no new QTLs) (calls 09_gene_lead_qtl_vs_prs_snp.py).
# Run: sbatch 10_HipSci_eQTL_pQTL_lookup/09_gene_lead_qtl_vs_prs_snp.sbatch   (after 07_match_snps_genes.sbatch)   (source config/config.sh; mkdir -p logs)
# Variables (config/config.sh): PROJECT_DIR, CODE_DIR, CONDA_SETUP; optional HIPSCI_DIR (default ${PROJECT_DIR}/HipSci_QTL) and HIPSCI_PYLIB. Individual-level data are NOT used.
# ---------------------------------------------------------------------------
#SBATCH --job-name=hipsci_genelead
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_PARTITION
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=logs/%x_%j.out
: "${PROJECT_DIR:?Set PROJECT_DIR and CODE_DIR first: source config/config.sh}"; : "${CODE_DIR:?}"
set -eo pipefail
D="${HIPSCI_DIR:-${PROJECT_DIR}/HipSci_QTL}"; S="${CODE_DIR}/10_HipSci_eQTL_pQTL_lookup"
eval "${CONDA_SETUP:-true}"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate rnaseq
export PYTHONPATH="${HIPSCI_PYLIB:+${HIPSCI_PYLIB}:}${PYTHONPATH:-}"
python "$S/09_gene_lead_qtl_vs_prs_snp.py" --eqtl "$D/raw/hipsci_mrna_gene_level_eqtl_genome.h5" --pqtl "$D/raw/param_protein_maxquant_peer_log_newpqtl_ensembl_gene_id_qtl_results_genome.h5" --snps "$D/ref/lead_snps_29.tsv" --tables "$D/tables" --ld "$D/ld"
