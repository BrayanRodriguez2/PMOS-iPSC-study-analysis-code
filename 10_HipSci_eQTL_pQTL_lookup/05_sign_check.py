#!/usr/bin/env python
"""
Release file: 10_HipSci_eQTL_pQTL_lookup/05_sign_check.py
Step 1 of the HipSci QTL matching: which allele does the beta of Mirauta et al. 2020 refer to?

Test (no new QTLs are computed): strong associations (p < 1e-8) of the Mirauta eQTL file are lifted over (GRCh37 -> GRCh38)
and joined by (Ensembl gene, variant) with the HipSci "ge" dataset of the eQTL Catalogue r8 (QTS000016 / QTD000361; beta = ALT allele, GRCh38).
The sign agreement is computed ASSUMING that the Mirauta beta refers to the SECOND allele of snp_id (chr_pos_A1_A2, A2 = ALT).
  - agreement  > 90 %  -> the assumption (beta = 2nd allele) is supported
  - agreement  < 10 %  -> the opposite (beta = 1st allele) is supported
  - otherwise          -> unclear: stop
For the pQTL file, sign agreement with the Mirauta eQTL (same snp_id coding) is computed on pairs strong (p < 1e-8) in both.
Outputs: tables/sign_check_summary.tsv, tables/sign_check_pairs_eqtl_vs_catalogue.tsv.gz (strong pairs only), work/strong_*.tsv.gz
"""
import argparse, os, sys, numpy as np, pandas as pd, h5py, duckdb
from pyliftover import LiftOver

ap = argparse.ArgumentParser()
ap.add_argument("--eqtl", required=True); ap.add_argument("--pqtl", required=True); ap.add_argument("--catalogue", required=True)
ap.add_argument("--chain", required=True); ap.add_argument("--out", required=True); ap.add_argument("--work", required=True)
ap.add_argument("--thr", type=float, default=1e-8)
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); os.makedirs(a.work, exist_ok=True)
COMP = str.maketrans("ACGT", "TGCA")

def strong(path, kind, thr):
    f = h5py.File(path, "r"); rows = []
    for g in f.keys():
        for ft in [x.decode() for x in f[g]["data/features"][:]]:
            p = f[g]["data/p_value_raw"][ft][:]; m = p < thr
            if not m.any(): continue
            ids = f[g]["data/snp_id"][ft][:][m]; b = f[g]["data/beta"][ft][:][m]; se = f[g]["data/beta_se"][ft][:][m]
            rows.append(pd.DataFrame({"gene": g, "feature": ft, "snp_id": [s.decode() for s in ids], "beta": b, "se": se, "p": p[m]}))
    df = pd.concat(rows, ignore_index=True); df.to_csv(os.path.join(a.work, f"strong_{kind}.tsv.gz"), sep="\t", index=False)
    print(kind, "strong pairs (p<%g):" % thr, len(df), "genes", df.gene.nunique(), flush=True); return df

E = strong(a.eqtl, "eqtl", a.thr); P = strong(a.pqtl, "pqtl", a.thr)

# ---- liftover of the variants of strong eQTL pairs
lo = LiftOver(a.chain)
u = E.snp_id.drop_duplicates().to_frame(); sp = u.snp_id.str.split("_", expand=True); u["chr"] = sp[0]; u["pos37"] = sp[1].astype(int); u["a1"] = sp[2]; u["a2"] = sp[3]
res = []
for c, p in zip(u.chr, u.pos37):
    r = lo.convert_coordinate("chr" + c, p - 1)
    res.append((r[0][1] + 1, r[0][2]) if r and len(r) == 1 else (np.nan, ""))
u["pos38"] = [x[0] for x in res]; u["strand"] = [x[1] for x in res]
print("variants:", len(u), "lifted:", int(u.pos38.notna().sum()), "strand '-':", int((u.strand == "-").sum()), flush=True)
u = u[u.pos38.notna()].copy(); u["pos38"] = u.pos38.astype(int)
neg = u.strand == "-"
u["g1"] = np.where(neg, u.a1.str.translate(COMP), u.a1); u["g2"] = np.where(neg, u.a2.str.translate(COMP), u.a2)  # alleles on the GRCh38 forward strand, same order as snp_id
J = E.merge(u[["snp_id", "chr", "pos38", "g1", "g2"]], on="snp_id")
J["palindromic"] = [set((x, y)) in ({"A", "T"}, {"C", "G"}) for x, y in zip(J.g1, J.g2)]

con = duckdb.connect(); con.register("m", J[["gene", "snp_id", "beta", "p", "chr", "pos38", "g1", "g2", "palindromic"]])
cat = con.execute(f"DESCRIBE SELECT * FROM read_parquet('{a.catalogue}')").df(); print(cat[["column_name", "column_type"]].to_string(index=False), flush=True)
q = f"""
SELECT m.gene, m.snp_id, m.chr, m.pos38, m.g1, m.g2, m.palindromic, m.beta AS beta_mirauta, m.p AS p_mirauta,
       c.ref, c.alt, c.beta AS beta_cat, c.se AS se_cat, c.pvalue AS p_cat, c.molecular_trait_id
FROM m JOIN read_parquet('{a.catalogue}') c
  ON c.gene_id = m.gene AND c.chromosome = m.chr AND c.position = m.pos38
WHERE c.pvalue < {a.thr} AND ((c.ref = m.g1 AND c.alt = m.g2) OR (c.ref = m.g2 AND c.alt = m.g1))
"""
X = con.execute(q).df()
X["cat_alt_is_second"] = (X.ref == X.g1) & (X.alt == X.g2)           # True: catalogue ALT == 2nd allele of snp_id
# catalogue effect expressed for the 2nd allele of snp_id
X["beta_cat_2nd"] = np.where(X.cat_alt_is_second, X.beta_cat, -X.beta_cat)
X["agree_if_2nd"] = np.sign(X.beta_mirauta) == np.sign(X.beta_cat_2nd)
X.to_csv(os.path.join(a.out, "sign_check_pairs_eqtl_vs_catalogue.tsv.gz"), sep="\t", index=False)

def summarize(df, label):
    n = len(df); k = int(df.agree_if_2nd.sum()); return {"test": label, "n_pairs": n, "n_agree_if_beta_is_2nd_allele": k, "pct_agree": round(100 * k / n, 2) if n else np.nan}
S = [summarize(X, "eQTL Mirauta vs Catalogue ge: all strong pairs"),
     summarize(X[~X.palindromic], "eQTL Mirauta vs Catalogue ge: non-palindromic"),
     summarize(X[X.cat_alt_is_second], "eQTL Mirauta vs Catalogue ge: catalogue ALT = 2nd allele (no flip)"),
     summarize(X[~X.cat_alt_is_second], "eQTL Mirauta vs Catalogue ge: catalogue ALT = 1st allele (flipped)")]
lead = X.sort_values("p_mirauta").drop_duplicates("gene"); S.append(summarize(lead, "eQTL Mirauta vs Catalogue ge: lead pair per gene"))
S.append(summarize(lead[~lead.palindromic], "eQTL Mirauta vs Catalogue ge: lead pair per gene, non-palindromic"))
for nm, thr2 in (("p<1e-12 both", 1e-12),):
    Y = X[(X.p_mirauta < thr2) & (X.p_cat < thr2)]; S.append(summarize(Y, f"eQTL Mirauta vs Catalogue ge: {nm}"))

# ---- pQTL vs Mirauta eQTL (same snp_id coding): strong in both
M = P.merge(E, on=["gene", "snp_id"], suffixes=("_p", "_e"))
M["agree"] = np.sign(M.beta_p) == np.sign(M.beta_e)
M.to_csv(os.path.join(a.work, "pairs_pqtl_vs_eqtl.tsv.gz"), sep="\t", index=False)
def sm2(df, label): n = len(df); k = int(df.agree.sum()); return {"test": label, "n_pairs": n, "n_agree_if_beta_is_2nd_allele": k, "pct_agree": round(100 * k / n, 2) if n else np.nan}
S.append(sm2(M, "pQTL vs Mirauta eQTL (same snp_id): all strong-in-both pairs"))
S.append(sm2(M.sort_values("p_p").drop_duplicates(["gene", "feature_p"]), "pQTL vs Mirauta eQTL: lead pair per protein"))
S.append(sm2(M[(M.p_p < 1e-12) & (M.p_e < 1e-12)], "pQTL vs Mirauta eQTL: p<1e-12 both"))
S = pd.DataFrame(S); S.to_csv(os.path.join(a.out, "sign_check_summary.tsv"), sep="\t", index=False); print(S.to_string(index=False))
