#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Release file: 10_HipSci_eQTL_pQTL_lookup/06_extract_1kg.sbatch
# Produces: for each of the 29 lead variants, a +-500 kb window of 1000 Genomes phase 3 (GRCh37, release 20130502), EUR samples only (n = 503), biallelic SNVs, read over HTTPS (full chromosome files are NOT downloaded); output ld/<rsid>.vcf.gz.
# Run: sbatch 10_HipSci_eQTL_pQTL_lookup/06_extract_1kg.sbatch   (after 00_build_ref_tables.py and 04_download_external.sbatch)   (source config/config.sh; mkdir -p logs)
# Variables (config/config.sh): PROJECT_DIR, CODE_DIR, CONDA_SETUP; optional HIPSCI_DIR (default ${PROJECT_DIR}/HipSci_QTL) and HIPSCI_PYLIB. Individual-level data are NOT used.
# ---------------------------------------------------------------------------
#SBATCH --job-name=hipsci_1kg
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_PARTITION
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=logs/%x_%j.out
: "${PROJECT_DIR:?Set PROJECT_DIR and CODE_DIR first: source config/config.sh}"; : "${CODE_DIR:?}"
set -eo pipefail
D="${HIPSCI_DIR:-${PROJECT_DIR}/HipSci_QTL}"; S="${CODE_DIR}/10_HipSci_eQTL_pQTL_lookup"
eval "${CONDA_SETUP:-true}"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate rnaseq
export PYTHONPATH="${HIPSCI_PYLIB:+${HIPSCI_PYLIB}:}${PYTHONPATH:-}"
set +e
mkdir -p "$D/ld"; cd "$D/ld"
awk 'NR>1 && $3=="EUR"{print $1}' "$D/raw_ext/integrated_call_samples_v3.20130502.ALL.panel" > eur_samples.txt; wc -l eur_samples.txt
B=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502
tail -n +2 "$D/ref/lead_snps_29.tsv" | cut -f1,2,3 | while IFS=$'\t' read -r rsid chr pos; do
  lo=$((pos-500000)); [ $lo -lt 1 ] && lo=1; hi=$((pos+500000))
  f=$B/ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz
  for try in 1 2 3; do
    bcftools view -S "$D/ld/eur_samples.txt" --force-samples -r ${chr}:${lo}-${hi} -m2 -M2 -v snps -Oz -o ${rsid}.vcf.gz "$f" && bcftools index -t -f ${rsid}.vcf.gz && break
    echo "retry $try $rsid" >&2; sleep 20
  done
  echo "$rsid chr$chr:$lo-$hi $(bcftools view -H ${rsid}.vcf.gz | wc -l) variants"; sleep 5
done
