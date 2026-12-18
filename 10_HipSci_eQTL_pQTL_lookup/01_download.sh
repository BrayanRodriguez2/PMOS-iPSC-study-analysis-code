#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Release file: 10_HipSci_eQTL_pQTL_lookup/01_download.sh
# Produces: the two complete HipSci QTL result files of Mirauta et al. 2020 (eLife), downloaded from Figshare into ${HIPSCI_DIR}/raw (third-party data, not part of this repository):
#   eQTL (gene level, 202 lines)  Figshare file 23656979, hipsci_mrna_gene_level_eqtl_genome.h5.zip   md5 eca02b74b71881b128bff7e3c94ef8fa
#   pQTL (protein level)          Figshare file 23655848, hipsci_protein_qtl_genome.h5.zip            md5 44cc231224afd7e2d1b59392215dd2a0
# Run: bash 10_HipSci_eQTL_pQTL_lookup/01_download.sh   (login node; source config/config.sh first). The md5 sums are the ones given by the Figshare API.
# ---------------------------------------------------------------------------
: "${PROJECT_DIR:?Set PROJECT_DIR first: source config/config.sh}"
set -eo pipefail
D="${HIPSCI_DIR:-${PROJECT_DIR}/HipSci_QTL}"; mkdir -p "$D/raw"; cd "$D/raw"
for id in 23655848 23656979; do
  curl -sS -L --retry 3 -OJ "https://ndownloader.figshare.com/files/$id"      # redirects to signed storage URLs
done
printf '%s  %s\n' eca02b74b71881b128bff7e3c94ef8fa hipsci_mrna_gene_level_eqtl_genome.h5.zip 44cc231224afd7e2d1b59392215dd2a0 hipsci_protein_qtl_genome.h5.zip | md5sum -c -
unzip -n hipsci_mrna_gene_level_eqtl_genome.h5.zip; unzip -n hipsci_protein_qtl_genome.h5.zip
ls -la
