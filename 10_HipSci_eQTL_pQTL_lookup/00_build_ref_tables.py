#!/usr/bin/env python
"""
Release file: 10_HipSci_eQTL_pQTL_lookup/00_build_ref_tables.py
Produces: the two small input tables of the HipSci lookup, derived from tables that are already in this repository (no external download):
  lead_snps_29.tsv       the 29 PRS lead variants (Moolhuijsen et al. 2026, Supplementary Table 2): rsid, chr, pos_grch37, pos_grch38, gene_label, risk/other allele (ST2),
                         reference/alternative allele (GRCh38), palindromic flag, risk-allele frequency in ST2
  candidate_genes_33.tsv the 33 locus-gene pairs of the consensus gene table (Table S7a of the manuscript): locus_rsid, gene_symbol
Input   : results/05_PRS/grs29_orientation.tsv (from 05_PRS/19_grs29.py) and results/08_preprint_tasks/s7a_vs_moolhuijsen_genes.tsv (from 08_preprint_tasks/04_s7a_vs_paper.py)
Usage   : python 00_build_ref_tables.py --grs29 results/05_PRS/grs29_orientation.tsv --s7a results/08_preprint_tasks/s7a_vs_moolhuijsen_genes.tsv --out ${HIPSCI_DIR}/ref
Software: python (pandas)
"""
import argparse, os
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--grs29", required=True); ap.add_argument("--s7a", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)

G = pd.read_csv(a.grs29, sep="\t")
pos37 = G.st2_variant_grch37.astype(str).str.split(":", expand=True)
assert (pos37[0].astype(str) == G.chr.astype(str)).all(), "chromosome of st2_variant_grch37 differs from chr"
L = pd.DataFrame({"rsid": G.rsid, "chr": G.chr, "pos_grch37": pos37[1].astype(int), "pos_grch38": G.pos_grch38, "gene_label": G.gene,
                  "st2_risk_allele": G.risk_allele, "st2_other_allele": G.other_allele, "ref_grch38": G.ref, "alt_grch38": G.alt,
                  "palindromic": G.palindromic, "st2_risk_freq": G.st2_risk_freq})
S = pd.read_csv(a.s7a, sep="\t")
C = S[["locus_rsid", "S7a_gene"]].rename(columns={"S7a_gene": "gene_symbol"})
assert set(C.locus_rsid) == set(L.rsid), "loci of the gene table and of the lead-variant table differ"
L.to_csv(os.path.join(a.out, "lead_snps_29.tsv"), sep="\t", index=False)
C.to_csv(os.path.join(a.out, "candidate_genes_33.tsv"), sep="\t", index=False)
print(f"lead variants: {len(L)}; locus-gene pairs: {len(C)}")
