#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Release file: 10_HipSci_eQTL_pQTL_lookup/04_download_external.sbatch
# Produces: external reference files for the beta-allele check and the proxy search (into raw_ext/): eQTL Catalogue r8 HipSci 'ge' dataset QTD000361 (nominal and permutation results; beta = ALT allele, GRCh38), UCSC hg19ToHg38 liftOver chain, 1000 Genomes phase 3 sample panel.
# Run: sbatch 10_HipSci_eQTL_pQTL_lookup/04_download_external.sbatch   (source config/config.sh; mkdir -p logs)
# Variables (config/config.sh): PROJECT_DIR, CODE_DIR, CONDA_SETUP; optional HIPSCI_DIR (default ${PROJECT_DIR}/HipSci_QTL) and HIPSCI_PYLIB. Individual-level data are NOT used.
# ---------------------------------------------------------------------------
#SBATCH --job-name=hipsci_ext_dl
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_PARTITION
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=logs/%x_%j.out
: "${PROJECT_DIR:?Set PROJECT_DIR and CODE_DIR first: source config/config.sh}"; : "${CODE_DIR:?}"
set -eo pipefail
D="${HIPSCI_DIR:-${PROJECT_DIR}/HipSci_QTL}"; S="${CODE_DIR}/10_HipSci_eQTL_pQTL_lookup"
O="$D/raw_ext"; mkdir -p "$O"; cd "$O"
EBI=http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/QTS000016/QTD000361
for f in QTD000361.permuted.parquet QTD000361.all.parquet; do
  for try in 1 2 3 4 5 6 7 8 9 10; do curl -sS -L -C - --retry 5 --retry-delay 10 -O "$EBI/$f" && break; echo "resuming $f (attempt $try)" >&2; sleep 15; done
done
curl -sS -L --retry 3 -O https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz
curl -sS -L --retry 3 -O https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel
ls -l "$O"; md5sum * > "$O/md5sum.downloaded.txt"
