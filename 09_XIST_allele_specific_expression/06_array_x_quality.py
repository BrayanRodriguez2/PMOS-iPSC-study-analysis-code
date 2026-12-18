#!/usr/bin/env python
"""
Release file: 09_XIST_allele_specific_expression/06_array_x_quality.py
Produces: quality of the donors' raw array calls on the non-PAR X chromosome (are the heterozygous X calls that define the ASE SNPs solid?), from the Illumina GTC files
          (genotype call, B-allele frequency BAF, Log R Ratio LRR, GenTrain score of the cluster).
Per line (donor array, IDs never written): X call rate and heterozygosity; X and autosomal LRR (X dosage of the donor); share of heterozygous calls with BAF off-centre (|BAF-0.5| > 0.15);
          the same for the SNPs actually used in the ASE analysis, split by XCI class; GenTrain score of those loci; agreement between the GTC call and the PLINK call; longest homozygous run on the X.
          internal/x_het_windows.tsv: heterozygous-call density per 5-Mb window of the X (used for the position plot in 07_loh_and_heterogeneity.py; derived from individual genotypes: do not publish).
Usage   : python 06_array_x_quality.py --gtc-dir D --snp-map bpm_snp_map.csv --bim b38.bim --metrics sample_intensity_metrics.tsv --line-donor-map map.tsv --sites-dir S --snp-level snp_level_counts.tsv.gz --tables-dir T --internal-dir I
          (--metrics: table with columns IID (array sample ID) and chip_position (GTC file stem); --line-donor-map: <line>\t<array sample ID>, no header; lines to analyse = lines.txt of --sites-dir)
Software: python (numpy, pandas)
"""
import argparse, glob, os, struct
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
for k in ("gtc-dir", "snp-map", "bim", "metrics", "line-donor-map", "sites-dir", "snp-level", "tables-dir", "internal-dir"):
    ap.add_argument("--" + k, required=True)
ap.add_argument("--min-depth", type=int, default=10); ap.add_argument("--window-mb", type=float, default=5.0)
a = ap.parse_args()
os.makedirs(a.tables_dir, exist_ok=True); os.makedirs(a.internal_dir, exist_ok=True)
PAR1_END, PAR2_START = 2781479, 155701383

class GTC:
    """Minimal GTC v3-v5 reader: 1002 genotypes (0 no call, 1 AA, 2 AB, 3 BB), 1012 BAF, 1013 LRR (same layout as the earlier BAF diagnostic)"""
    def __init__(self, p):
        self.b = open(p, "rb").read(); assert self.b[:3] == b"gtc"
        n = struct.unpack_from("<i", self.b, 4)[0]; self.toc = dict(struct.unpack_from("<Hi", self.b, 8 + 6 * k) for k in range(n))
    def arr(self, i, dt):
        off = self.toc[i]; n = struct.unpack_from("<i", self.b, off)[0]; return np.frombuffer(self.b, dtype=dt, count=n, offset=off + 4)

snpmap = pd.read_csv(a.snp_map, dtype={"Chromosome": str})
row_of = snpmap.reset_index().groupby("Name")["index"].agg(["first", "count"]); row_of = row_of[row_of["count"] == 1]["first"]
gen_train = snpmap["GenTrain Score"].to_numpy(); chrom = snpmap["Chromosome"].to_numpy()
auto_rows = np.where(np.isin(chrom, [str(i) for i in range(1, 23)]))[0]
bim = pd.read_csv(a.bim, sep=r"\s+", header=None, names=["chr", "name", "cm", "pos", "a1", "a2"], dtype={"chr": str})
bx = bim[(bim.chr == "X") & (bim.pos > PAR1_END) & (bim.pos < PAR2_START) & bim.name.isin(row_of.index)].copy()
bx["row"] = row_of.loc[bx.name].to_numpy(); bx = bx.sort_values("pos")
print(f"X non-PAR loci with a unique manifest row: {len(bx):,}", flush=True)
rows_x = bx.row.to_numpy(); pos_x = bx.pos.to_numpy(); name2row = dict(zip(bx.name, bx.row))

lines = [l.strip() for l in open(os.path.join(a.sites_dir, "lines.txt")) if l.strip()]
l2d = dict(l.rstrip("\n").split("\t")[:2] for l in open(a.line_donor_map) if l.strip())
met = pd.read_csv(a.metrics, sep="\t", dtype={"IID": str}).set_index("IID")
SL = pd.read_csv(a.snp_level, sep="\t", dtype={"chrom": str})
SL = SL[(SL.tag == "X") & (SL.n >= a.min_depth) & ~SL.third_allele_flag & ~SL.ambiguous_gene]

wins = np.arange(0, 156_100_000 + a.window_mb * 1e6, a.window_mb * 1e6)
out, wrows = [], []
for line in lines:
    g = GTC(glob.glob(os.path.join(a.gtc_dir, "*", met.loc[l2d[line], "chip_position"] + ".gtc"))[0])
    gt, baf, lrr = g.arr(1002, "u1"), g.arr(1012, "<f4"), g.arr(1013, "<f4")
    gx = gt[rows_x]; called = gx > 0; het = gx == 2; bx_baf = baf[rows_x]
    ga = gt[auto_rows]
    r = {"line": line, "n_X_loci": len(rows_x), "X_call_rate": called.mean(), "X_het_rate": het.sum() / called.sum(), "autosome_het_rate": (ga == 2).sum() / (ga > 0).sum(),
         "X_LRR_median": float(np.nanmedian(lrr[rows_x])), "X_LRR_sd": float(np.nanstd(lrr[rows_x])), "autosome_LRR_median": float(np.nanmedian(lrr[auto_rows])),
         "X_het_median_abs_BAF_dev": float(np.nanmedian(np.abs(bx_baf[het] - 0.5))), "X_het_share_BAF_off_centre": float(np.nanmean(np.abs(bx_baf[het] - 0.5) > 0.15)),
         "X_hom_median_BAF_dev_from_pure": float(np.nanmedian(np.minimum(bx_baf[gx == 1], 1 - bx_baf[gx == 1])))}
    # longest run of consecutive called homozygous loci (a long run = homozygous stretch of the donor's X)
    ci = np.where(called)[0]; best = cur = 0; bs = be = cs = 0
    for j, is_het in enumerate(het[ci]):
        if is_het:
            cur = 0
        else:
            if cur == 0: cs = j
            cur += 1
            if cur > best: best, bs, be = cur, cs, j
    r["X_longest_hom_run_loci"] = int(best); r["X_longest_hom_run_Mb"] = round((pos_x[ci[be]] - pos_x[ci[bs]]) / 1e6, 2) if best else 0
    # used SNPs by class
    u = SL[SL.line == line]; u = u[u.rsid.isin(name2row)]; ur = u.rsid.map(name2row).to_numpy()
    u = u.assign(gtc_gt=gt[ur], baf=baf[ur], gts=gen_train[ur]); u["off"] = np.abs(u.baf - 0.5)
    for k, lab in (("X_subject", "subject"), ("X_escape", "escape"), ("X_variable_escape", "variable"), ("X_unlisted", "unlisted")):
        s = u[u.klass == k]
        r.update({f"used_{lab}_n": len(s), f"used_{lab}_gtc_het_agreement": float((s.gtc_gt == 2).mean()) if len(s) else np.nan,
                  f"used_{lab}_median_abs_BAF_dev": float(s.off.median()) if len(s) else np.nan, f"used_{lab}_share_BAF_off_centre": float((s.off > 0.15).mean()) if len(s) else np.nan,
                  f"used_{lab}_median_GenTrain": float(s.gts.median()) if len(s) else np.nan, f"used_{lab}_min_GenTrain": float(s.gts.min()) if len(s) else np.nan})
    out.append(r)
    bi = np.digitize(pos_x, wins) - 1
    for w in np.unique(bi):
        m = bi == w
        wrows.append((line, int(wins[w] / 1e6), int(called[m].sum()), int(het[m].sum()), float(np.nanmedian(lrr[rows_x][m]))))
    print(line, "done", flush=True)
T = pd.DataFrame(out); T.round(4).to_csv(os.path.join(a.tables_dir, "array_x_quality_per_line.tsv"), sep="\t", index=False)
pd.DataFrame(wrows, columns=["line", "window_start_Mb", "n_called", "n_het", "median_LRR"]).to_csv(os.path.join(a.internal_dir, "x_het_windows.tsv"), sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 50)
print(T.round(3).T.to_string())
