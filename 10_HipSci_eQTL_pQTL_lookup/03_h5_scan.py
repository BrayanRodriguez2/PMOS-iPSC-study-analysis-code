#!/usr/bin/env python
"""
Release file: 10_HipSci_eQTL_pQTL_lookup/03_h5_scan.py
Inspection only (no association analysis): scans the two HipSci QTL result files of Mirauta et al. 2020 (eLife; Figshare, GRCh37, 202 iPSC lines) and reports
  1. number of groups/features and feature-ID types
  2. snp_id format (examples, pattern check), chromosomes
  3. fields present (is there a number_samples field? per-feature sample numbers?)
  4. SNPs per feature and distribution of the raw p-values (nominal, all SNPs of the window?)
  5. apparent cis window (distance of the tested SNPs to the gene start/end)
  6. presence of the 33 candidate genes (by symbol -> Ensembl gene id; pQTL also by gene_name in the metadata)
  7. presence of the 29 lead SNPs (by GRCh37 position; snp_id has no rsID) and allele agreement with the ST2 alleles
Outputs (tables only; no association results are extracted): tables/h5_scan_*.tsv
Usage: python 03_h5_scan.py --eqtl E.h5 --pqtl P.h5 --snps lead_snps_29.tsv --genes candidate_genes_33.tsv --gtf gencode.gtf --out tables
"""
import argparse, collections, os, re
import numpy as np, pandas as pd, h5py

ap = argparse.ArgumentParser()
ap.add_argument("--eqtl", required=True); ap.add_argument("--pqtl", required=True); ap.add_argument("--snps", required=True); ap.add_argument("--genes", required=True)
ap.add_argument("--gtf", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
SN = pd.read_csv(a.snps, sep="\t"); GN = pd.read_csv(a.genes, sep="\t")
tpos = {}                                          # (chr, pos37) -> row
for r in SN.itertuples(): tpos[(int(r.chr), int(r.pos_grch37))] = r
tpos_arr = {c: np.array(sorted(p for (cc, p) in tpos if cc == c)) for c in set(c for c, _ in tpos)}
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
# gene symbol -> Ensembl ids (GENCODE v50; ids without version)
sym2ens = collections.defaultdict(set)
with open(a.gtf) as fh:
    for ln in fh:
        if ln[0] == "#": continue
        c = ln.split("\t", 8)
        if c[2] == "gene":
            gi = re.search(r'gene_id "([^".]+)', c[8]).group(1); gn = re.search(r'gene_name "([^"]+)"', c[8]).group(1); sym2ens[gn].add(gi)
genes = list(dict.fromkeys(GN.gene_symbol)); print("candidate genes:", len(genes), flush=True)

RX = re.compile(rb"^(\d+|X|Y|MT)_(\d+)_([ACGT]+)_([ACGT]+)$")
def scan(path, kind):
    f = h5py.File(path, "r"); roots = list(f.keys()); rows = []; hist = np.zeros(20, np.int64); tot = nan_p = nan_b = 0
    ex = []; badfmt = 0; nchk = 0; fields = set(); snp_hit = collections.defaultdict(lambda: {"features": 0, "ids": set(), "gene": set()}); allpos = []
    for i, k in enumerate(roots):
        g = f[k]
        if i == 0:
            g.visititems(lambda n, o: fields.add(n.split("/")[0] + "/" + n.split("/")[1]) if n.count("/") >= 1 else fields.add(n))
        feats = [x.decode() for x in g["data/features"][:]]
        md = {n: g["metadata/" + n][:] for n in g["metadata"]}
        chrom = int(md["chromosome"][0]); st = int(md["start"][0]); en = int(md["end"][0])
        for ft in feats:
            pos = g["data/position"][ft][:]; p = g["data/p_value_raw"][ft][:]; b = g["data/beta"][ft][:]; ids = g["data/snp_id"][ft][:]
            n = len(pos); tot += n; nan_p += int(np.isnan(p).sum()); nan_b += int(np.isnan(b).sum())
            hist += np.histogram(p[~np.isnan(p)], bins=20, range=(0, 1))[0]
            if len(ex) < 5 and i % 997 == 0: ex.extend([s.decode() for s in ids[:1]])
            if i % 20 == 0:
                nchk += n; badfmt += sum(1 for s in ids[::5] if not RX.match(s)) * 5
            row = {"group": k, "feature": ft, "chrom": chrom, "start": st, "end": en, "n_snps": n, "n_unique_pos": len(np.unique(pos)), "min_pos": int(pos.min()), "max_pos": int(pos.max()),
                   "up_of_start": st - int(pos.min()), "down_of_end": int(pos.max()) - en, "frac_p_lt_0.05": float((p < 0.05).mean()), "frac_p_lt_0.001": float((p < 0.001).mean()),
                   "min_p_raw": float(np.nanmin(p)) if n else np.nan}
            if kind == "pqtl":
                row.update({"gene_name": md["gene_name"][0].decode(), "nlines": int(md["protein_nlines"][0]), "strand": int(md["feature_strand"][0])})
            rows.append(row)
            if chrom in tpos_arr:
                m = np.isin(pos, tpos_arr[chrom])
                for j in np.where(m)[0]:
                    r = tpos[(chrom, int(pos[j]))]; h = snp_hit[r.rsid]; h["features"] += 1; h["ids"].add(ids[j].decode()); h["gene"].add(row.get("gene_name", k))
        if (i + 1) % 2000 == 0: print(kind, i + 1, "/", len(roots), flush=True)
    return pd.DataFrame(rows), hist, dict(total_snp_feature_pairs=tot, nan_p=nan_p, nan_beta=nan_b, example_snp_ids=ex, snp_id_format_violations_in_sample=badfmt, snp_id_checked=nchk,
                                          n_roots=len(roots), fields=sorted(fields)), snp_hit

out = {}
for kind, path in (("eqtl", a.eqtl), ("pqtl", a.pqtl)):
    T, hist, info, hits = scan(path, kind); out[kind] = (T, hist, info, hits)
    T.to_csv(os.path.join(a.out, f"h5_scan_features_{kind}.tsv.gz"), sep="\t", index=False)
    print("=====", kind, flush=True); print({k: v for k, v in info.items()}, flush=True)
    print("features:", len(T), "groups:", T.group.nunique(), "chromosomes:", sorted(T.chrom.unique()))
    print("SNPs/feature: min %d median %d mean %.0f max %d" % (T.n_snps.min(), T.n_snps.median(), T.n_snps.mean(), T.n_snps.max()))
    print("raw p histogram (20 bins, share):", np.round(hist / hist.sum(), 4).tolist(), "total pairs", int(hist.sum()))
    print("p<0.05 share per feature: median %.3f; min p per feature quantiles (5,25,50,75,95):" % T["frac_p_lt_0.05"].median(), T.min_p_raw.quantile([.05, .25, .5, .75, .95]).round(6).tolist())
    print("distance SNP start-of-window upstream of gene start (bp): min %d median %d max %d; downstream of gene end: min %d median %d max %d" %
          (T.up_of_start.min(), T.up_of_start.median(), T.up_of_start.max(), T.down_of_end.min(), T.down_of_end.median(), T.down_of_end.max()))
    print("features with SNPs farther than 250 kb from [start,end]: up %d, down %d" % ((T.up_of_start > 250000).sum(), (T.down_of_end > 250000).sum()))
    print("gene length median %d" % (T.end - T.start).median())
    if kind == "pqtl": print("nlines per protein: min %d median %d max %d; n proteins per gene group: %s" % (T.nlines.min(), T.nlines.median(), T.nlines.max(), T.groupby("group").size().value_counts().to_dict()))
    pd.DataFrame({"bin_low": np.arange(20) / 20, "n_pairs": hist}).to_csv(os.path.join(a.out, f"h5_scan_pvalue_hist_{kind}.tsv"), sep="\t", index=False)

# candidate genes
rows = []
E, P = out["eqtl"][0], out["pqtl"][0]
for gsym in genes:
    ens = sorted(sym2ens.get(gsym, []))
    e = E[E.group.isin(ens)]; p = P[(P.gene_name == gsym) | P.group.isin(ens)]
    rows.append({"gene_symbol": gsym, "ensembl_ids_gencode_v50": ",".join(ens), "in_eqtl": len(e) > 0, "eqtl_n_snps": int(e.n_snps.max()) if len(e) else 0,
                 "in_pqtl": len(p) > 0, "pqtl_features": ",".join(p.feature), "pqtl_gene_name": ",".join(sorted(set(p.gene_name))), "pqtl_nlines": ",".join(map(str, p.nlines)), "pqtl_n_snps": int(p.n_snps.max()) if len(p) else 0})
TG = pd.DataFrame(rows); TG.to_csv(os.path.join(a.out, "h5_scan_candidate_genes.tsv"), sep="\t", index=False)
print(TG.to_string(index=False)); print("eQTL:", int(TG.in_eqtl.sum()), "/", len(TG), " pQTL:", int(TG.in_pqtl.sum()), "/", len(TG))

# lead SNPs
rows = []
for r in SN.itertuples():
    rec = {"rsid": r.rsid, "chr": r.chr, "pos_grch37": r.pos_grch37, "st2_alleles": r.st2_risk_allele + "/" + r.st2_other_allele, "palindromic": r.palindromic}
    for kind in ("eqtl", "pqtl"):
        h = out[kind][3].get(r.rsid)
        ids = sorted(h["ids"]) if h else []
        rec[f"{kind}_n_features_testing"] = h["features"] if h else 0; rec[f"{kind}_snp_ids"] = ";".join(ids)
        ok = []
        for s in ids:
            al = set(s.split("_")[2:4]); s2 = {r.st2_risk_allele, r.st2_other_allele}; s2c = {COMP[x] for x in s2}
            ok.append("same" if al == s2 else ("complement" if al == s2c else "different"))
        rec[f"{kind}_allele_check_vs_ST2"] = ";".join(ok)
    rows.append(rec)
TS = pd.DataFrame(rows); TS.to_csv(os.path.join(a.out, "h5_scan_lead_snps.tsv"), sep="\t", index=False)
print(TS.to_string(index=False)); print("eQTL present:", int((TS.eqtl_n_features_testing > 0).sum()), "/ 29   pQTL present:", int((TS.pqtl_n_features_testing > 0).sum()), "/ 29")
