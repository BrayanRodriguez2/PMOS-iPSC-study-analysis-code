#!/usr/bin/env python
"""
Release file: 10_HipSci_eQTL_pQTL_lookup/07_match_snps_genes.py
Match of the 29 PRS lead SNPs (Moolhuijsen 2026, ST2) x their candidate genes (S7a consensus table) in the COMPLETE HipSci eQTL / pQTL results
(Mirauta et al. 2020; GRCh37). No new QTLs are computed: only existing beta / p-values are extracted.

For each (locus SNP, candidate gene, feature):
  * gene not in the file                         -> "gene not tested in iPSC (not quantified in HipSci)"
  * SNP (exact position and alleles) in the feature's cis window -> direct
  * otherwise best proxy (1000 Genomes phase 3, EUR, GRCh37; r2 >= 0.8; highest r2) among the variants tested for THAT feature (i.e. within +-250 kb of the gene)
  * no direct and no proxy                       -> "SNP not available"
Beta is harmonised to the RISK allele of the lead SNP (for a proxy: to the proxy allele that travels with the risk allele in EUR).
The allele of the Mirauta beta is a parameter (--beta-allele second|first), set from the sign check against the eQTL Catalogue (05_sign_check.py).
BH-FDR is computed over the tested pairs, separately for eQTL and pQTL.
"""
import argparse, os, subprocess, numpy as np, pandas as pd, h5py

ap = argparse.ArgumentParser()
ap.add_argument("--eqtl", required=True); ap.add_argument("--pqtl", required=True); ap.add_argument("--snps", required=True); ap.add_argument("--genes", required=True)
ap.add_argument("--genemap", required=True, help="tables/h5_scan_candidate_genes.tsv (symbol -> Ensembl ids)"); ap.add_argument("--ld", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--beta-allele", choices=["second", "first"], default="second"); ap.add_argument("--r2-min", type=float, default=0.8)
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
comp = lambda x: COMP[x]
PAL = lambda x, y: {x, y} in ({"A", "T"}, {"C", "G"})

SN = pd.read_csv(a.snps, sep="\t"); GN = pd.read_csv(a.genes, sep="\t"); GM = pd.read_csv(a.genemap, sep="\t").fillna("")

# ------------------------------------------------------------------ LD of each lead SNP (1000G EUR)
def ld_table(r):
    vcf = os.path.join(a.ld, f"{r.rsid}.vcf.gz")
    txt = subprocess.run(["bcftools", "query", "-f", "%POS\t%ID\t%REF\t%ALT[\t%GT]\n", vcf], capture_output=True, text=True, check=True).stdout
    rows = [l.split("\t") for l in txt.splitlines()]
    if not rows: return None, {"found": False, "why": "no variants in window"}
    pos = np.array([int(x[0]) for x in rows]); ids = [x[1] for x in rows]; ref = [x[2] for x in rows]; alt = [x[3] for x in rows]
    G = np.array([[(ord(g[0]) - 48) + (ord(g[2]) - 48) if len(g) >= 3 and g[0] in "01" and g[2] in "01" else np.nan for g in x[4:]] for x in rows], dtype=float)
    k = [i for i in range(len(pos)) if pos[i] == r.pos_grch37 and {ref[i], alt[i]} in ({r.st2_risk_allele, r.st2_other_allele}, {comp(r.st2_risk_allele), comp(r.st2_other_allele)})]
    if not k: return None, {"found": False, "why": "lead SNP not in 1000G phase 3 EUR (biallelic SNV, same alleles)"}
    i = k[0]; risk = r.st2_risk_allele if {ref[i], alt[i]} == {r.st2_risk_allele, r.st2_other_allele} else comp(r.st2_risk_allele)
    d = G[i] if risk == alt[i] else 2 - G[i]
    X = G.copy(); m = np.nanmean(X, 1, keepdims=True); X = X - m; X = np.nan_to_num(X)
    dd = np.nan_to_num(d - np.nanmean(d)); den = np.sqrt((X ** 2).sum(1) * (dd ** 2).sum())
    with np.errstate(invalid="ignore", divide="ignore"): rr = (X @ dd) / den
    T = pd.DataFrame({"pos": pos, "kg_id": ids, "ref": ref, "alt": alt, "r": rr, "r2": rr ** 2, "alt_freq_eur": np.nanmean(G, 1) / 2})
    return T, {"found": True, "risk_freq_1kg": float(np.nanmean(d) / 2), "n_eur": int(G.shape[1])}

LD, LDINFO = {}, {}
for r in SN.itertuples(): LD[r.rsid], LDINFO[r.rsid] = ld_table(r)
pd.DataFrame([{"rsid": k, **v, "st2_risk_freq": float(SN.set_index("rsid").loc[k, "st2_risk_freq"]), "palindromic": bool(SN.set_index("rsid").loc[k, "palindromic"])} for k, v in LDINFO.items()]).to_csv(os.path.join(a.out, "ld_lead_snps_1000G_EUR.tsv"), sep="\t", index=False)

# ------------------------------------------------------------------ feature access
class H5:
    def __init__(s, path, kind): s.f = h5py.File(path, "r"); s.kind = kind
    def features(s, gene_row, symbol):
        out = []
        ens = [x for x in str(gene_row["ensembl_ids_gencode_v50"]).split(",") if x]
        for g in s.f.keys():
            if g in ens or (s.kind == "pqtl" and s.f[g]["metadata/gene_name"][0].decode() == symbol):
                for ft in [x.decode() for x in s.f[g]["data/features"][:]]:
                    out.append((g, ft))
        return out
    def get(s, g, ft):
        d = s.f[g]; snp = [x.decode().split("_") for x in d["data/snp_id"][ft][:]]
        T = pd.DataFrame(snp, columns=["chr", "pos", "a1", "a2"]); T["pos"] = T.pos.astype(int)
        T["beta"] = d["data/beta"][ft][:]; T["se"] = d["data/beta_se"][ft][:]; T["p"] = d["data/p_value_raw"][ft][:]; T["p_emp"] = d["data/empirical_feature_p_value"][ft][:]
        meta = {"chrom": int(d["metadata/chromosome"][0]), "start": int(d["metadata/start"][0]), "end": int(d["metadata/end"][0])}
        if s.kind == "pqtl": meta.update(symbol=d["metadata/gene_name"][0].decode(), nlines=int(d["metadata/protein_nlines"][0]))
        else: meta.update(nlines=202)
        return T, meta

STATUS_NOGENE = "gene not tested in iPSC (not quantified in HipSci)"; STATUS_NOSNP = "SNP not available"

def pick(T, r):
    """Return (row of T, type, r2, risk_linked_allele, note, candidates) for the lead SNP r in the feature table T."""
    sets = ({r.st2_risk_allele, r.st2_other_allele}, {comp(r.st2_risk_allele), comp(r.st2_other_allele)})
    cand = T[(T.pos == r.pos_grch37)]
    for i, c in cand.iterrows():
        if {c.a1, c.a2} == sets[0]: return c, "direct", 1.0, r.st2_risk_allele, "", None
        if {c.a1, c.a2} == sets[1]: return c, "direct", 1.0, comp(r.st2_risk_allele), "alleles on the complementary strand", None
    L = LD.get(r.rsid)
    if L is None: return None, STATUS_NOSNP, np.nan, None, "lead SNP absent from 1000G EUR (" + LDINFO[r.rsid]["why"] + "); no proxy possible", None
    M = T.merge(L, on="pos"); M = M[[ {x, y} == {z, w} for x, y, z, w in zip(M.a1, M.a2, M.ref, M.alt)]]
    best = M[M.pos != r.pos_grch37].r2.max()
    M = M[(M.r2 >= a.r2_min) & (M.pos != r.pos_grch37)].copy()
    if M.empty: return None, STATUS_NOSNP, np.nan, None, "no proxy with r2>=%.1f among the variants of the gene window (best available r2: %s)" % (a.r2_min, "NA" if pd.isna(best) else "%.2f" % best), None
    M["dist"] = (M.pos - r.pos_grch37).abs(); M = M.sort_values(["r2", "dist"], ascending=[False, True])
    b = M.iloc[0]; linked = b.alt if b.r > 0 else b.ref
    return b, "proxy", float(b.r2), linked, "", M

rows, cands = [], []
H = {"eqtl": H5(a.eqtl, "eqtl"), "pqtl": H5(a.pqtl, "pqtl")}
for r in SN.itertuples():
    for gsym in GN[GN.locus_rsid == r.rsid].gene_symbol:
        gm = GM[GM.gene_symbol == gsym].iloc[0]
        for kind in ("eqtl", "pqtl"):
            feats = H[kind].features(gm, gsym)
            base = {"locus": r.rsid + " (" + r.gene_label + ")", "snp_original": r.rsid, "chr": r.chr, "pos_grch37": r.pos_grch37, "risk_allele": r.st2_risk_allele, "other_allele": r.st2_other_allele,
                    "lead_palindromic": bool(r.palindromic), "gene_symbol": gsym, "ensembl_id": gm.ensembl_ids_gencode_v50}
            if not feats:
                rows.append({**base, "kind": kind, "uniprot": "", "status": STATUS_NOGENE, "type": "", "note": "not present in the file"}); continue
            for g, ft in feats:
                T, meta = H[kind].get(g, ft)
                b, typ, r2, linked, note, M = pick(T, r)
                dist = max(0, meta["start"] - r.pos_grch37, r.pos_grch37 - meta["end"]); lf = LDINFO[r.rsid].get("risk_freq_1kg", np.nan)
                rec = {**base, "lead_maf_1000G_EUR": (min(lf, 1 - lf) if lf == lf else np.nan), "lead_dist_to_gene_bp": dist, "lead_in_cis_window": dist <= 250000, "kind": kind, "ensembl_id": g, "uniprot": ft if kind == "pqtl" else "", "n_lines": meta["nlines"], "n_snps_in_window": len(T), "gene_start": meta["start"], "gene_end": meta["end"]}
                if b is None:
                    rows.append({**rec, "status": STATUS_NOSNP, "type": "", "r2": np.nan, "note": (note + ("; lead SNP outside the cis window (+-250 kb) of the gene" if dist > 250000 else "") + ("; MAF 1000G EUR %.3f (<0.05: probably removed by the MAF filter in HipSci)" % rec["lead_maf_1000G_EUR"] if rec["lead_maf_1000G_EUR"] < 0.05 else "")).strip("; ")}); continue
                if M is not None:
                    M2 = M.copy(); M2.insert(0, "kind", kind); M2.insert(1, "snp_original", r.rsid); M2.insert(2, "gene_symbol", gsym); M2.insert(3, "feature", ft); cands.append(M2.head(10))
                a1, a2 = b.a1, b.a2; ba = a2 if a.beta_allele == "second" else a1
                beta_r = b.beta if ba == linked else -b.beta
                tested_pal = PAL(a1, a2)
                notes = [note] if note else []
                if r.palindromic or tested_pal:
                    notes.append("palindromic SNP: the strand cannot be resolved from the alleles; ST2 risk-allele frequency %.3f vs 1000G EUR %.3f%s" % (r.st2_risk_freq, lf, " (MAF ~0.5: the frequency does not resolve the orientation)" if abs(r.st2_risk_freq - 0.5) < 0.1 else ""))
                rows.append({**rec, "type": typ, "r2": r2, "tested_snp": f"{r.chr}_{int(b.pos)}_{a1}_{a2}", "tested_rsid_1000G": (b.get("kg_id") if typ == "proxy" else r.rsid),
                             "tested_alleles": f"{a1}/{a2}", "beta_allele_assumed": ba, "risk_linked_allele": linked, "beta_raw": b.beta, "beta_risk": beta_r, "se": b.se, "p": b.p, "p_empirical_feature": b.p_emp,
                             "tested_palindromic": tested_pal, "note": "; ".join(notes)})

R = pd.DataFrame(rows)
def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n); prev = 1.0
    for rank, i in zip(range(n, 0, -1), o[::-1]): prev = min(prev, p[i] * n / rank); q[i] = prev
    return q
for kind in ("eqtl", "pqtl"):
    m = (R.kind == kind) & R.p.notna(); R.loc[m, "fdr_bh"] = bh(R.loc[m, "p"]); R.loc[m, "n_tests_fdr"] = int(m.sum())
    R.loc[m, "status"] = np.where(R.loc[m, "fdr_bh"] < 0.05, "associated (FDR < 0.05)", "tested, no association")
    R[R.kind == kind].drop(columns="kind").to_csv(os.path.join(a.out, f"match_{kind}.tsv"), sep="\t", index=False)
if cands: pd.concat(cands).to_csv(os.path.join(a.out, "proxy_candidates_top10.tsv"), sep="\t", index=False)
print(R.groupby(["kind", "status"]).size().to_string()); print(R.groupby(["kind", "type"]).size().to_string())
