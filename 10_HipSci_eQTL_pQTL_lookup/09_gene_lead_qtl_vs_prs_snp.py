#!/usr/bin/env python
"""
Release file: 10_HipSci_eQTL_pQTL_lookup/09_gene_lead_qtl_vs_prs_snp.py
Context for the lookup (no new QTLs): for every tested (lead SNP, gene, feature) row of match_{eqtl,pqtl}.tsv, report the gene's OWN strongest cis variant stored in the
Mirauta file (summary_data/min_p_value_*: variant, nominal p, cis-adjusted p) and its LD (r2, 1000G EUR) with the PMOS lead SNP.
This distinguishes "the PMOS lead SNP is not associated" from "the gene has a cis-QTL driven by an independent variant".
Output: tables/gene_own_lead_qtl_vs_prs_snp.tsv
"""
import argparse, os, subprocess, numpy as np, pandas as pd, h5py
ap = argparse.ArgumentParser()
ap.add_argument("--eqtl", required=True); ap.add_argument("--pqtl", required=True); ap.add_argument("--snps", required=True); ap.add_argument("--tables", required=True); ap.add_argument("--ld", required=True)
a = ap.parse_args()
SN = pd.read_csv(a.snps, sep="\t").set_index("rsid"); comp = {"A": "T", "C": "G", "G": "C", "T": "A"}

def r2_with_lead(rsid, pos2, al2):
    r = SN.loc[rsid]
    txt = subprocess.run(["bcftools", "query", "-f", "%POS\t%REF\t%ALT[\t%GT]\n", os.path.join(a.ld, f"{rsid}.vcf.gz")], capture_output=True, text=True, check=True).stdout
    rows = [l.split("\t") for l in txt.splitlines()]
    pos = np.array([int(x[0]) for x in rows]); G = np.array([[(ord(g[0]) - 48) + (ord(g[2]) - 48) for g in x[3:]] for x in rows], float)
    def find(p, alleles):
        for i in range(len(pos)):
            if pos[i] == p and {rows[i][1], rows[i][2]} == set(alleles): return i
        return None
    i1 = find(r.pos_grch37, (r.st2_risk_allele, r.st2_other_allele)) or find(r.pos_grch37, (comp[r.st2_risk_allele], comp[r.st2_other_allele]))
    i2 = find(pos2, al2)
    if i1 is None or i2 is None: return np.nan
    return float(np.corrcoef(G[i1], G[i2])[0, 1] ** 2)

out = []
for kind, path in (("eqtl", a.eqtl), ("pqtl", a.pqtl)):
    f = h5py.File(path, "r"); M = pd.read_csv(os.path.join(a.tables, f"match_{kind}.tsv"), sep="\t")
    M = M[M.p.notna() | (M.status == "SNP not available")]
    for r in M.itertuples():
        d = f[r.ensembl_id]; ft = r.uniprot if kind == "pqtl" else r.ensembl_id
        pv = d["data/p_value_raw"][ft][:]; k = int(np.argmin(pv))          # strongest cis variant of this feature (nominal p)
        sid = d["data/snp_id"][ft][:][k].decode(); c, p2, x, y = sid.split("_")
        out.append({"kind": kind, "snp_original": r.snp_original, "gene_symbol": r.gene_symbol, "feature": ft, "gene_own_lead_snp": sid, "gene_own_lead_p": float(pv[k]),
                    "gene_own_lead_p_cis_adjusted": float(d["data/empirical_feature_p_value"][ft][:][k]), "gene_own_lead_beta": float(d["data/beta"][ft][:][k]),
                    "r2_with_PRS_lead_SNP": r2_with_lead(r.snp_original, int(p2), (x, y)), "PRS_snp_p": r.p})
pd.DataFrame(out).to_csv(os.path.join(a.tables, "gene_own_lead_qtl_vs_prs_snp.tsv"), sep="\t", index=False)
print(pd.DataFrame(out).round(4).to_string(index=False))
