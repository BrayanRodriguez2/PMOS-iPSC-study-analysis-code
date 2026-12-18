#!/usr/bin/env python
"""
Release file: 09_XIST_allele_specific_expression/00_make_xci_status_table.py
Produces: the table of X-chromosome inactivation (XCI) status per gene used by 04_ase_analysis.py and 07_loh_and_heterogeneity.py (variable XCI_STATUS_TSV):
          columns gene_id (Ensembl, version removed), gene_name, status (escape / variable / inactive), start, end (GENCODE v19 coordinates, GRCh37; only used to drop pseudo-autosomal genes).
Input   : Supplementary Table 1 of Tukiainen et al. 2017, Nature 550:244-248 (https://doi.org/10.1038/nature24265), file Suppl.Table.1.xlsx inside the supplementary archive
          41586_2017_BFnature24265_MOESM3_ESM.zip (third-party data: download it from the journal website; it is not part of this repository). The column "Combined XCI status" is used.
Usage   : python 00_make_xci_status_table.py --xlsx Suppl.Table.1.xlsx --out xci_status_tukiainen2017_suppl_table1.tsv
Software: python (pandas, openpyxl)
"""
import argparse
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--xlsx", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args()
T = pd.read_excel(a.xlsx, header=1)                                   # row 1 = study group labels, row 2 = column names
T = T[["Gene ID", "Gene name", "Combined XCI status", "Start position", "End position"]].dropna(subset=["Combined XCI status"])
T["Combined XCI status"] = T["Combined XCI status"].astype(str).str.strip().str.lower()
T = T[T["Combined XCI status"].isin(["escape", "variable", "inactive"])].copy()
T["gene_id"] = T["Gene ID"].astype(str).str.replace(r"\.\d+$", "", regex=True)
out = pd.DataFrame({"gene_id": T.gene_id, "gene_name": T["Gene name"], "status": T["Combined XCI status"], "start": T["Start position"].astype(int), "end": T["End position"].astype(int)})
out.to_csv(a.out, sep="\t", index=False)
print(out.status.value_counts().to_dict())
