#!/usr/bin/env python
"""
Release file: 09_XIST_allele_specific_expression/08_heterogeneity_HEL363.py
Produces: dispersion (Cochran chi-square / df) of the minor-allele fraction among X SNPs of XCI-subject genes for the lines HEL363.2 (XIST-low, partially biallelic),
          HEL349.4 and HEL361.2 (eroded references), and for the five lines with normal XIST used in 07_loh_and_heterogeneity.py.
Method  : IDENTICAL to 07_loh_and_heterogeneity.py (same filters: depth >= 10, no third allele, no ambiguous gene; XCI-subject genes; biallelic SNP = minor fraction >= 0.10;
          Cochran statistic sum((m - n p)^2 / (n p (1 - p))) with p = pooled fraction, df = k - 1, requires >= 3 SNPs). Two complementary views are added:
          (a) the same statistic on ALL XCI-subject SNPs (mono-allelic ones included), (b) a gene-level table, and (c) a parametric-bootstrap check of the statistic in (a).
Outputs : <tables-dir>/heterogeneity_HEL363_vs_references.tsv, <tables-dir>/heterogeneity_HEL363_gene_level.tsv
Usage   : python 08_heterogeneity_HEL363.py --snp-level snp_level_counts.tsv.gz --tables-dir T
Software: python (numpy, pandas, scipy)
"""
import argparse, os
import numpy as np, pandas as pd
from scipy import stats

ap = argparse.ArgumentParser()
ap.add_argument("--snp-level", required=True); ap.add_argument("--tables-dir", required=True)
ap.add_argument("--target", default="HEL363.2"); ap.add_argument("--eroded", default="HEL349.4,HEL361.2")
ap.add_argument("--normal-lines", default="HEL362.1,HEL364.2,HEL350.3,HEL348.1,HEL358.1")
ap.add_argument("--min-depth", type=int, default=10); ap.add_argument("--mono", type=float, default=0.05); ap.add_argument("--bi", type=float, default=0.10)
ap.add_argument("--n-boot", type=int, default=20000); ap.add_argument("--seed", type=int, default=7)
a = ap.parse_args(); os.makedirs(a.tables_dir, exist_ok=True)

D = pd.read_csv(a.snp_level, sep="\t", dtype={"chrom": str})
D = D[(D.n >= a.min_depth) & ~D.third_allele_flag & ~D.ambiguous_gene].copy()
D["mono"] = D.frac < a.mono; D["bi"] = D.frac >= a.bi
X = D[D.tag == "X"].sort_values(["line", "pos"])

def cochran(m, n):                       # same function as in 07_loh_and_heterogeneity.py
    m = np.asarray(m, float); n = np.asarray(n, float); p = m.sum() / n.sum()
    if len(m) < 3 or p in (0, 1): return np.nan, np.nan, np.nan, np.nan
    chi = ((m - n * p) ** 2 / (n * p * (1 - p))).sum(); df = len(m) - 1
    return p, chi, df, stats.chi2.sf(chi, df)

rng = np.random.default_rng(a.seed)
def boot_p(n, p, chi_obs):               # SNP-level binomial noise only; minor allele = min(k, n-k) as in the data
    n = np.asarray(n, int); k = rng.binomial(n, p, size=(a.n_boot, len(n))); mi = np.minimum(k, n - k)
    pp = mi.sum(axis=1) / n.sum(); chi = (((mi - n * pp[:, None]) ** 2) / (n * pp[:, None] * (1 - pp[:, None]))).sum(axis=1)
    return float((chi >= chi_obs).mean())

rows = []
groups = [("target", [a.target])] + [("eroded_reference", a.eroded.split(","))] + [("normal_XIST", a.normal_lines.split(","))]
for grp, ls in groups:
    for l in ls:
        s = X[(X.line == l) & (X.klass == "X_subject")]; b = s[s.bi]
        p_b, chi_b, df_b, pv_b = cochran(b.minor, b.n); p_a, chi_a, df_a, pv_a = cochran(s.minor, s.n)
        rows.append({"group": grp, "line": l, "n_subject_snps": len(s), "n_subject_genes": s.gene_symbol.nunique(), "share_mono": s.mono.mean(), "share_ge_0.20": (s.frac >= .20).mean(),
                     "biallelic_n_snps": len(b), "biallelic_n_genes": b.gene_symbol.nunique(), "biallelic_pooled_fraction": p_b, "biallelic_chi2": chi_b, "biallelic_df": df_b,
                     "biallelic_chi2_per_df": chi_b / df_b if df_b == df_b else np.nan, "biallelic_p": pv_b,
                     "all_subject_pooled_fraction": p_a, "all_subject_chi2": chi_a, "all_subject_df": df_a, "all_subject_chi2_per_df": chi_a / df_a if df_a == df_a else np.nan, "all_subject_p": pv_a,
                     "all_subject_bootstrap_p": boot_p(s.n, p_a, chi_a) if df_a == df_a else np.nan})
T = pd.DataFrame(rows); T.round(5).to_csv(os.path.join(a.tables_dir, "heterogeneity_HEL363_vs_references.tsv"), sep="\t", index=False)
print(T.round(4).to_string(index=False))

s = X[(X.line == a.target) & (X.klass == "X_subject")]
G = s.groupby("gene_symbol").agg(n_snps=("frac", "size"), pos_Mb=("pos", lambda x: round(x.median() / 1e6, 1)), total_depth=("n", "sum"), minor_reads=("minor", "sum"), median_fraction=("frac", "median"))
G["minor_fraction_pooled"] = G.minor_reads / G.total_depth
G["call"] = np.where(G.median_fraction >= a.bi, "biallelic", np.where(G.median_fraction < a.mono, "mono-allelic", "intermediate"))
G = G.sort_values("pos_Mb"); G.round(4).to_csv(os.path.join(a.tables_dir, "heterogeneity_HEL363_gene_level.tsv"), sep="\t")
print(G.round(3).to_string()); print(G.call.value_counts().to_dict())
