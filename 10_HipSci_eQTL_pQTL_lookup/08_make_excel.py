#!/usr/bin/env python
"""
Release file: 10_HipSci_eQTL_pQTL_lookup/08_make_excel.pyBuilds the supplementary Excel table (sheets eQTL, pQTL, README) from tables/match_{eqtl,pqtl}.tsv and tables/sign_check_summary.tsv.
Usage: python 08_make_excel.py --tables tables --out tables/HipSci_QTL_lookup_29_PRS_SNPs.xlsx"""
import argparse, os, numpy as np, pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

ap = argparse.ArgumentParser(); ap.add_argument("--tables", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--direction-ambiguous", default="rs853854", help="comma-separated lead SNPs whose beta sign cannot be interpreted (palindromic, MAF ~0.5)")
a = ap.parse_args()
COLS = [("locus", "Locus (lead SNP, label)"), ("snp_original", "Original SNP"), ("risk_allele", "Risk allele (ST2)"), ("other_allele", "Other allele"), ("lead_palindromic", "Lead SNP palindromic"),
        ("tested_snp", "Tested SNP (GRCh37 chr_pos_A1_A2)"), ("tested_rsid_1000G", "Tested SNP rsID"), ("type", "Type (direct/proxy)"), ("r2", "r2 (1000G EUR)"),
        ("ensembl_id", "Gene (Ensembl)"), ("gene_symbol", "Gene symbol"), ("uniprot", "UniProt (pQTL)"), ("n_lines", "Lines (n)"),
        ("risk_linked_allele", "Risk-linked allele of tested SNP"), ("beta_risk", "Beta (per risk allele)"), ("direction", "Direction (vs risk allele)"), ("p", "P (nominal)"), ("fdr_bh", "FDR (BH)"),
        ("status", "Status"), ("note", "Notes")]
sc = pd.read_csv(os.path.join(a.tables, "sign_check_summary.tsv"), sep="\t").set_index("test")
wb = Workbook(); hdr = PatternFill("solid", fgColor="DDE6F0"); gray = PatternFill("solid", fgColor="F2F2F2")
tabs = {}
for kind, title in (("eqtl", "eQTL"), ("pqtl", "pQTL")):
    COLS_K = [x for x in COLS if not (kind == "eqtl" and x[0] == "uniprot")]       # the eQTL sheet has no protein column
    d = pd.read_csv(os.path.join(a.tables, f"match_{kind}.tsv"), sep="\t", keep_default_na=False, na_values=[""])
    d["type"] = d.type.fillna("")
    if kind == "eqtl": d["uniprot"] = ""
    d["direction"] = np.where(d.snp_original.isin(a.direction_ambiguous.split(",")) & d.beta_risk.notna(), "direction ambiguous", "")
    d["n_lines"] = d.n_lines.astype("Int64"); d["lead_palindromic"] = d.lead_palindromic.map({True: "yes", False: "no"})
    tabs[kind] = d
    ws = wb.create_sheet(title); ws.append([c[1] for c in COLS_K])
    for r in d.itertuples(index=False):
        row = r._asdict(); ws.append([None if (isinstance(row.get(c), float) and np.isnan(row.get(c))) or row.get(c) is pd.NA else row.get(c) for c, _ in COLS_K])
    for c in ws[1]: c.font = Font(bold=True); c.fill = hdr; c.alignment = Alignment(wrap_text=True, vertical="top")
    for i, (c, _) in enumerate(COLS_K, 1):
        ws.column_dimensions[get_column_letter(i)].width = {"note": 70, "status": 34, "locus": 24, "tested_snp": 22}.get(c, 14)
        if c in ("beta_risk",):
            for cell in ws[get_column_letter(i)][1:]: cell.number_format = "0.000"
        if c in ("p", "fdr_bh"):
            for cell in ws[get_column_letter(i)][1:]: cell.number_format = "0.0000"
        if c == "r2":
            for cell in ws[get_column_letter(i)][1:]: cell.number_format = "0.00"
    ws.freeze_panes = "C2"; ws.auto_filter.ref = ws.dimensions
    for row in ws.iter_rows(min_row=2):
        if row[[c for c, _ in COLS_K].index("status")].value not in ("tested, no association", "associated (FDR < 0.05)"):
            for cell in row: cell.fill = gray

def n(d, s): return int((d.status == s).sum())
E, P = tabs["eqtl"], tabs["pqtl"]
def pct(t): return "%.1f%% (%d/%d)" % (sc.loc[t, "pct_agree"], sc.loc[t, "n_agree_if_beta_is_2nd_allele"], sc.loc[t, "n_pairs"])
RD = [
 ["Lookup of the 29 PRS lead SNPs (Moolhuijsen et al. 2026, Supplementary Table 2) and their candidate genes in the complete HipSci cis-eQTL and cis-pQTL summary statistics (Mirauta et al. 2020, eLife)"],
 [""],
 ["Question: is the risk allele of each lead SNP associated with the mRNA level (eQTL) or protein abundance (pQTL) of its candidate genes in iPSCs? Only existing summary statistics were matched; no new QTLs were computed and no other genes were analysed."],
 [""],
 ["SHEETS"],
 ["eQTL / pQTL: one row per lead SNP x candidate gene (consensus gene table of Supplementary Table S7a) x feature (pQTL: one row per UniProt protein/isoform quantified for the gene)."],
 [""],
 ["DATA"],
 ["HipSci iPSC lines (202 lines with matched RNA and protein data); linear mixed model (LIMIX) with PEER factors and kinship; cis window = gene body +/- 250 kb, MAF > 5%; genome build GRCh37; all variants of the window were tested, p-values are nominal (Figshare project 84233, 'QTL datasets for Population-scale proteome variation in human induced pluripotent stem cells'; eQTL file hipsci_mrna_gene_level_eqtl_genome, pQTL file hipsci_protein_qtl_genome)."],
 ["Lines (n): eQTL, 202 (design; no per-test sample number is stored in the file); pQTL, number of lines in which the protein was quantified (protein_nlines)."],
 [""],
 ["COLUMNS"],
 ["Tested SNP: the lead SNP itself when present in the cis window of the gene (type 'direct'); otherwise the variant with the highest r2 >= 0.8 (1000 Genomes phase 3, EUR, n = 503, GRCh37) among the variants tested for that gene/protein (type 'proxy'). Proxy r2 is the squared genotype correlation with the lead SNP."],
 ["Beta (per risk allele): effect of one copy of the risk allele (ST2) of the lead SNP; for proxies, of the proxy allele that travels with the risk allele (sign of the EUR genotype correlation). Units: eQTL, normalised log expression (PEER-adjusted); pQTL, log protein abundance (TMT, PEER-adjusted); both in units of the Mirauta pipeline, not comparable between eQTL and pQTL."],
 ["P (nominal): p_value_raw of the file. FDR (BH): Benjamini-Hochberg across the tested pairs of the sheet (eQTL: %d tests; pQTL: %d tests; rows with several isoforms of the same gene count as separate tests)." % (int(E.n_tests_fdr.max()), int(P.n_tests_fdr.max()))],
 ["Status: 'associated (FDR < 0.05)' / 'tested, no association' (tested, FDR >= 0.05) / 'SNP not available' (gene quantified, but neither the lead SNP nor a proxy with r2 >= 0.8 was tested for it) / 'gene not tested in iPSC (not quantified in HipSci)' (gene or protein not in the HipSci file)."],
 [""],
 ["BETA ALLELE (verified, not documented by the authors)"],
 ["The Mirauta files do not state the allele of beta. snp_id is chr_pos_A1_A2 (A1 = reference, A2 = alternative). Assuming beta refers to A2, the sign agrees with the eQTL Catalogue release 8 HipSci 'ge' dataset (QTD000361; beta = ALT allele; GRCh38; variants lifted over with the UCSC hg19ToHg38 chain) in %s of the variant-gene pairs with p < 1e-8 in both datasets (%s considering only the strongest variant per gene). In the Mirauta pQTL, beta agrees in sign with the Mirauta eQTL of the same gene and variant in %s of the pairs with p < 1e-8 in both (%s of the pairs with p < 1e-12). Beta was therefore interpreted as the effect of the second allele (A2) of snp_id." % (pct("eQTL Mirauta vs Catalogue ge: all strong pairs"), pct("eQTL Mirauta vs Catalogue ge: lead pair per gene"), pct("pQTL vs Mirauta eQTL (same snp_id): all strong-in-both pairs"), pct("pQTL vs Mirauta eQTL: p<1e-12 both"))],
 ["Note: the eQTL Catalogue dataset contains the same HipSci iPSC lines (322 donors), so this check validates the allele coding but is not an independent replication of the effects."],
 [""],
 ["CAVEATS"],
 ["The beta_se field of the Mirauta files is not consistent with the reported p-values (e.g. |beta/beta_se| >> expected for p ~ 0.1), so no standard error is reported here; use the p-value (and FDR) for inference."],
 ["Direction (vs risk allele): 'direction ambiguous' marks rows whose beta sign cannot be interpreted relative to the ST2 risk allele (palindromic lead SNP with MAF ~0.5, so strand/allele orientation cannot be resolved from alleles or frequency; rs853854, MAPRE1). Beta, P and FDR are unchanged; only the direction of effect should not be interpreted."],
 ["Palindromic SNPs (A/T, C/G): the strand cannot be resolved from the alleles alone; the orientation was checked against the risk-allele frequency in ST2 vs 1000G EUR (flagged in Notes; for MAF ~0.5 the frequency does not resolve the orientation)."],
 ["'SNP not available' cases are mostly lead SNPs with MAF < 5% (filtered in HipSci) or absent from the genotype set; the best available r2 within the gene window is reported in Notes. 'Not available' / 'not tested' are not evidence of absence of an effect."],
 ["Power: with 202 lines (pQTL: 44-202) only moderate effects are detectable at FDR 5%; the lead SNPs are GWAS variants for a polygenic phenotype and their effects on the candidate genes may be small or tissue-specific."],
 ["Candidate gene symbols were mapped to Ensembl IDs with GENCODE v50 and matched to the Ensembl 75 IDs of the HipSci files; no gene was added to or removed from the S7a consensus table."],
]
ws = wb["Sheet"]; ws.title = "README"
for r in RD: ws.append(r)
ws.column_dimensions["A"].width = 160
for row in ws.iter_rows():
    for c in row: c.alignment = Alignment(wrap_text=True, vertical="top")
    if row[0].value in ("SHEETS", "DATA", "COLUMNS", "BETA ALLELE (verified, not documented by the authors)", "CAVEATS"): row[0].font = Font(bold=True)
ws["A1"].font = Font(bold=True, size=12)
wb.move_sheet("README", offset=2)
wb.save(a.out); print("saved", a.out, {k: v.status.value_counts().to_dict() for k, v in tabs.items()})
