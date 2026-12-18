#!/usr/bin/env python
"""
Release file: 09_XIST_allele_specific_expression/07_loh_and_heterogeneity.py
Produces: follow-up checks of the X-chromosome ASE analysis (04_ase_analysis.py), all from the SNP-level allele counts:
  1a  position of the minor-allele fraction along the X (all SNPs mono-allelic or only a segment?), with the heterozygous-call density of the donor array
  1b  which allele is expressed at mono-allelic X SNPs (reference or alternative); haplotype is not assessable (no phased X)
  1d  loss-of-heterozygosity (LOH) screen on the autosomes: runs of consecutive array-heterozygous SNPs that are mono-allelic in the RNA, per line and chromosome
  X dosage proxy: expression of escape genes relative to XCI-subject genes in the stranded normalised counts (a line that lost one X is expected to lose ~half of the escape-gene expression)
  2   homogeneity of the minor-allele fraction within lines with biallelic X expression, and overlap of the biallelic genes between lines
  3   comparison of the main results with depth >= 20 and fraction >= 0.20
Outputs : <tables-dir>/*.tsv (aggregated: per line / per chromosome / per gene; no genotypes) and <fig-dir>/Figure_S*_*.png/.pdf
Usage   : python 07_loh_and_heterogeneity.py --snp-level snp_level_counts.tsv.gz --tables-dir T --fig-dir F --internal-dir I --xist-norm norm_counts_symbol.tsv.gz --xci-status status.tsv
Software: python (numpy, pandas, scipy, matplotlib)
"""
import argparse, os, itertools
import numpy as np, pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ap = argparse.ArgumentParser()
ap.add_argument("--snp-level", required=True); ap.add_argument("--tables-dir", required=True); ap.add_argument("--fig-dir", required=True); ap.add_argument("--internal-dir", required=True)
ap.add_argument("--xist-norm", required=True); ap.add_argument("--xci-status", required=True)
ap.add_argument("--focal", default="HEL352.2,HEL349.4,HEL362.1,HEL357.1", help="lines of the X-position figure")
ap.add_argument("--biallelic-lines", default="HEL362.1,HEL364.2,HEL350.3,HEL348.1,HEL358.1")
ap.add_argument("--min-depth", type=int, default=10); ap.add_argument("--mono", type=float, default=0.05); ap.add_argument("--bi", type=float, default=0.10)
a = ap.parse_args()
for d in (a.tables_dir, a.fig_dir):
    os.makedirs(d, exist_ok=True)
FOCAL = a.focal.split(","); BILINES = a.biallelic_lines.split(","); ERODED = ["HEL349.4", "HEL361.2"]
C = {"X_subject": "#2a78d6", "X_escape": "#c0392b", "X_variable_escape": "#e08a00", "X_unlisted": "#888888"}; INK = "#222"; MUTED = "#888"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "axes.edgecolor": "#555", "axes.labelcolor": "#222", "xtick.color": "#444", "ytick.color": "#444", "axes.titlesize": 9, "axes.titleweight": "bold", "savefig.dpi": 300, "pdf.fonttype": 42})
CEN = (58.1, 63.9)        # approximate X centromere (GRCh38, Mb)
XIST_MB = 73.84

D = pd.read_csv(a.snp_level, sep="\t", dtype={"chrom": str})
D = D[(D.n >= a.min_depth) & ~D.third_allele_flag & ~D.ambiguous_gene].copy()
D["mono"] = D.frac < a.mono; D["bi"] = D.frac >= a.bi
lines = sorted(D.line.unique(), key=lambda l: l)
X = D[D.tag == "X"].sort_values(["line", "pos"]); A = D[D.tag == "A"].copy()
A["cnum"] = A.chrom.str.replace("chr", "").astype(int)
wf = os.path.join(a.internal_dir, "x_het_windows.tsv"); W = pd.read_csv(wf, sep="\t") if os.path.exists(wf) else None      # from 06_array_x_quality.py (optional)

# ---------------------------------------------------------------- 1a: position along X
rows = []
pool = X[~X.line.isin(["HEL352.2", "HEL349.4"])]; esc_pool = pool[pool.klass == "X_escape"]; p_esc_bi = esc_pool.bi.mean()
for l in lines:
    d = X[X.line == l]; r = {"line": l, "n_X_snps": len(d), "n_mono": int(d.mono.sum()), "n_biallelic": int(d.bi.sum()), "share_biallelic": d.bi.mean()}
    for lab, m in (("p_arm", d.pos < CEN[0] * 1e6), ("q_arm", d.pos > CEN[1] * 1e6)):
        s = d[m]; r[f"{lab}_n"] = len(s); r[f"{lab}_share_biallelic"] = s.bi.mean() if len(s) else np.nan
    best = cur = 0; bs = be = cs = 0
    flags = d.mono.to_numpy(); pos = d.pos.to_numpy()
    for i, f in enumerate(flags):
        if f:
            if cur == 0: cs = i
            cur += 1
            if cur > best: best, bs, be = cur, cs, i
        else:
            cur = 0
    r["longest_mono_run_snps"] = best; r["longest_mono_run_Mb"] = round((pos[be] - pos[bs]) / 1e6, 1) if best else 0
    e = d[d.klass == "X_escape"]; r["n_escape_snps"] = len(e); r["n_escape_mono"] = int(e.mono.sum())
    # chance of that many mono-allelic escape SNPs if the line had two X chromosomes in the proportions seen in the other lines (binomial; pooled rate of mono escape SNPs)
    r["p_escape_mono_given_other_lines"] = stats.binom.sf(int(e.mono.sum()) - 1, len(e), 1 - p_esc_bi) if len(e) else np.nan
    rows.append(r)
T1 = pd.DataFrame(rows); T1.round(4).to_csv(os.path.join(a.tables_dir, "x_position_summary.tsv"), sep="\t", index=False)
print("pooled rate of biallelic escape SNPs in the other 10 lines: %.3f (n=%d)" % (p_esc_bi, len(esc_pool)))
print(T1.round(3).to_string(index=False), flush=True)

def panel(ax, l, strip=None):
    d = X[X.line == l]
    for k, mk in (("X_subject", "o"), ("X_unlisted", "o"), ("X_variable_escape", "s"), ("X_escape", "D")):
        s = d[d.klass == k]; filled = k == "X_subject"
        ax.scatter(s.pos / 1e6, s.frac, s=14 if filled else 18, marker=mk, facecolor=C[k] if filled else "none", edgecolor="none" if filled else C[k], alpha=.8, lw=.8)
    ax.axhline(a.bi, color=MUTED, ls=":", lw=.7); ax.axvspan(*CEN, color="#eeeeee", zorder=0); ax.axvline(XIST_MB, color=INK, lw=.6, ls="--")
    ax.set_xlim(0, 157); ax.set_ylim(-.03, .55); ax.set_ylabel("Minor-allele\nfraction")
    ax.text(0.995, 0.93, f"{l}  (n = {len(d)} SNPs)", transform=ax.transAxes, ha="right", va="top", fontsize=8, fontweight="bold")
    if strip is not None and W is not None:
        w = W[W.line == l]; strip.bar(w.window_start_Mb + 2.5, w.n_het / w.n_called.clip(lower=1), width=4.6, color="#9aa7b8"); strip.axvspan(*CEN, color="#eeeeee", zorder=0)
        strip.set_xlim(0, 157); strip.set_ylim(0, .45); strip.set_ylabel("Array het.\nrate", fontsize=7); strip.set_yticks([0, .2, .4])

fig = plt.figure(figsize=(7.6, 8.8)); gs = fig.add_gridspec(len(FOCAL) * 3, 1, height_ratios=[3, 1, .9] * len(FOCAL), hspace=.12)       # third row of each group = spacer
for i, l in enumerate(FOCAL):
    ax = fig.add_subplot(gs[3 * i]); st = fig.add_subplot(gs[3 * i + 1], sharex=ax); panel(ax, l, st); plt.setp(ax.get_xticklabels(), visible=False)
    if i < len(FOCAL) - 1: plt.setp(st.get_xticklabels(), visible=False)
    ax.text(-.09, 1.02, "ABCDEFGH"[i], transform=ax.transAxes, fontsize=11, fontweight="bold")
st.set_xlabel("Position on chromosome X (Mb, GRCh38)")
fig.legend(handles=[Line2D([], [], marker="o", ls="", color=C["X_subject"], label="XCI-subject gene", ms=4), Line2D([], [], marker="D", ls="", mfc="none", mec=C["X_escape"], label="Escape gene", ms=4),
                    Line2D([], [], marker="s", ls="", mfc="none", mec=C["X_variable_escape"], label="Variable escape", ms=4), Line2D([], [], marker="o", ls="", mfc="none", mec=C["X_unlisted"], label="Not in list", ms=4),
                    Line2D([], [], color=INK, ls="--", lw=.8, label="XIST"), Line2D([], [], color="#cccccc", lw=5, label="centromere")], loc="upper center", ncol=6, frameon=False, fontsize=6.5, bbox_to_anchor=(.5, .94))
fig.savefig(os.path.join(a.fig_dir, "Figure_S1_X_position_focal.png"), bbox_inches="tight"); fig.savefig(os.path.join(a.fig_dir, "Figure_S1_X_position_focal.pdf"), bbox_inches="tight"); plt.close(fig)
order = list(pd.read_csv(os.path.join(a.tables_dir, "ase_per_line_summary.tsv"), sep="\t").line)
fig, axes = plt.subplots(len(order), 1, figsize=(7.6, 1.45 * len(order)), sharex=True, gridspec_kw={"hspace": .15})
for ax, l in zip(axes, order): panel(ax, l)
axes[-1].set_xlabel("Position on chromosome X (Mb, GRCh38); lines ordered by XIST (lowest at top)")
fig.savefig(os.path.join(a.fig_dir, "Figure_S2_X_position_all_lines.png"), bbox_inches="tight"); fig.savefig(os.path.join(a.fig_dir, "Figure_S2_X_position_all_lines.pdf"), bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- 1b: expressed allele at mono-allelic X SNPs
rows = []
for l in lines:
    for tag, d in (("X", X[X.line == l]), ("autosome", A[A.line == l])):
        m = d[d.mono]; exp_ref = (m.count_ref / m.n > 0.5)
        allr = d.count_ref.sum() / d.n.sum()
        rows.append({"line": l, "set": tag, "n_mono_snps": len(m), "expressed_allele_is_reference": int(exp_ref.sum()), "share_reference": exp_ref.mean() if len(m) else np.nan,
                     "binom_p_vs_0.5": stats.binomtest(int(exp_ref.sum()), len(m), .5).pvalue if len(m) else np.nan, "reference_fraction_all_reads": allr})
T1b = pd.DataFrame(rows); T1b.round(4).to_csv(os.path.join(a.tables_dir, "x_expressed_allele.tsv"), sep="\t", index=False)
print(T1b[T1b.set == "X"].round(3).to_string(index=False), flush=True)

# ---------------------------------------------------------------- 1d: autosomal LOH screen (runs of mono-allelic informative SNPs along each chromosome)
IMPR = {"H19", "IGF2", "KCNQ1OT1", "KCNQ1", "CDKN1C", "SNRPN", "SNURF", "MEG3", "DLK1", "RTL1", "PEG3", "MEST", "NNAT", "GNAS", "PLAGL1", "MAGEL2", "NDN", "MKRN3", "ZDBF2", "PEG10", "GRB10", "INPP5F", "IGF2R", "ZIM2", "NAP1L5", "L3MBTL1", "BLCAP", "PHLDA2", "SLC22A18", "TP73", "DIRAS3", "ZNF597", "ZNF331", "RB1", "WT1"}
rows, runs = [], []
for l in lines:
    d = A[A.line == l].sort_values(["cnum", "pos"]); q = d.mono.mean(); N = len(d)
    for c, g in d.groupby("cnum"):
        k = int(g.mono.sum()); p = stats.binomtest(k, len(g), max(q, 1e-4), alternative="greater").pvalue
        rows.append({"line": l, "chrom": c, "n_snps": len(g), "n_mono": k, "share_mono": k / len(g), "line_background_mono_rate": q, "binom_p_excess": p})
        cur = []; recs = g[["pos", "mono", "gene_symbol"]].to_numpy()
        for pos, mono, gs_ in list(recs) + [(0, False, "")]:
            if mono: cur.append((pos, gs_))
            else:
                if len(cur) >= 3:
                    k2 = len(cur); pr = N * q ** k2
                    runs.append({"line": l, "chrom": c, "start_Mb": cur[0][0] / 1e6, "end_Mb": cur[-1][0] / 1e6, "span_Mb": (cur[-1][0] - cur[0][0]) / 1e6, "n_snps": k2, "approx_p": min(1.0, pr),
                                 "imprinted_gene_in_run": ",".join(sorted({x[1] for x in cur if x[1] in IMPR})), "genes": ",".join(sorted({x[1] for x in cur})[:8])})
                cur = []
def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]; out = np.empty(n); out[o] = np.minimum(q, 1); return out
TA = pd.DataFrame(rows); TA["q_BH"] = bh(TA.binom_p_excess); TA.round(5).to_csv(os.path.join(a.tables_dir, "autosome_mono_by_chromosome.tsv"), sep="\t", index=False)
TR = pd.DataFrame(runs).sort_values("approx_p") if runs else pd.DataFrame(columns=["line", "chrom", "start_Mb", "end_Mb", "span_Mb", "n_snps", "approx_p", "imprinted_gene_in_run", "genes"])
TR.round(6).to_csv(os.path.join(a.tables_dir, "autosome_mono_runs.tsv"), sep="\t", index=False)
bg = TA.groupby("line").line_background_mono_rate.first()
print("autosomal mono-allelic SNP rate per line (<%.2f):" % a.mono, bg.round(4).to_dict())
print("autosome chromosome-line pairs with q_BH < 0.05: %d of %d; runs of >=3 consecutive mono SNPs: %d (approx_p < 0.01: %d)" % ((TA.q_BH < .05).sum(), len(TA), len(TR), int((TR.approx_p < .01).sum()) if len(TR) else 0))
print(TR.head(12).round(5).to_string(index=False), flush=True)
# heat map: share of mono-allelic informative SNPs per chromosome, X included (X is expected to be high because of XCI)
H = TA.pivot(index="line", columns="chrom", values="share_mono").reindex(order)
H["X"] = [X[X.line == l].mono.mean() for l in H.index]
fig, ax = plt.subplots(figsize=(8.2, 3.9)); im = ax.imshow(H.to_numpy(), aspect="auto", cmap="Greys", vmin=0, vmax=.5)
ax.set_xticks(range(H.shape[1])); ax.set_xticklabels([str(c) for c in H.columns], fontsize=7); ax.set_yticks(range(len(H))); ax.set_yticklabels(H.index, fontsize=7)
ax.set_xlabel("Chromosome"); ax.spines[:].set_visible(False); cb = fig.colorbar(im, ax=ax, fraction=.03); cb.set_label(f"Share of SNPs with minor-allele fraction < {a.mono:.2f}", fontsize=7)
ax.axvline(H.shape[1] - 1.5, color="white", lw=2)
fig.savefig(os.path.join(a.fig_dir, "Figure_S3_mono_allelic_share_by_chromosome.png"), bbox_inches="tight"); fig.savefig(os.path.join(a.fig_dir, "Figure_S3_mono_allelic_share_by_chromosome.pdf"), bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- X dosage proxy: escape vs XCI-subject gene expression (all 14 lines of the stranded counts)
N = pd.read_csv(a.xist_norm, sep="\t", index_col=0); L = np.log2(N.astype(float) + 1)
st = pd.read_csv(a.xci_status, sep="\t"); st = st[(st.start > 2781479) & (st.start < 155701383)]            # non-PAR genes only
ok = L.index[(L.median(axis=1) >= 4)]
rel = L.sub(L.median(axis=1), axis=0)
def gset(s): return [g for g in st[st.status == s].gene_name if g in ok]
ge, gi = gset("escape"), gset("inactive")
Td = pd.DataFrame({"line": L.columns, "delta_log2_escape_genes": [rel.loc[ge, c].median() for c in L.columns], "delta_log2_inactive_genes": [rel.loc[gi, c].median() for c in L.columns]})
Td["escape_minus_inactive"] = Td.delta_log2_escape_genes - Td.delta_log2_inactive_genes; Td["n_escape_genes"] = len(ge); Td["n_inactive_genes"] = len(gi)
z = (Td.escape_minus_inactive - Td.escape_minus_inactive.median()) / (1.4826 * (Td.escape_minus_inactive - Td.escape_minus_inactive.median()).abs().median()); Td["robust_z"] = z
Td.round(3).to_csv(os.path.join(a.tables_dir, "x_dosage_escape_vs_inactive_expression.tsv"), sep="\t", index=False)
print(Td.sort_values("escape_minus_inactive").round(3).to_string(index=False), flush=True)

# ---------------------------------------------------------------- 2: homogeneity within lines and overlap of biallelic genes between lines
def cochran(m, n):
    m = np.asarray(m, float); n = np.asarray(n, float); p = m.sum() / n.sum()
    if len(m) < 3 or p in (0, 1): return np.nan, np.nan, np.nan
    chi = ((m - n * p) ** 2 / (n * p * (1 - p))).sum(); df = len(m) - 1
    return p, chi / df, stats.chi2.sf(chi, df)
rows = []
for l in order:
    s = X[(X.line == l) & (X.klass == "X_subject")]; b = s[s.bi]; au = A[(A.line == l) & A.bi]
    p_all, r_all, pv_all = cochran(s.minor, s.n); p_b, r_b, pv_b = cochran(b.minor, b.n); p_a, r_a, pv_a = cochran(au.minor, au.n)
    rows.append({"line": l, "n_subject_snps": len(s), "median": s.frac.median(), "IQR_low": s.frac.quantile(.25), "IQR_high": s.frac.quantile(.75), "share_mono": s.mono.mean(),
                 "share_0.05_0.20": ((s.frac >= a.mono) & (s.frac < .20)).mean(), "share_ge_0.20": (s.frac >= .20).mean(), "n_biallelic_snps": len(b), "n_biallelic_genes": b.gene_symbol.nunique(),
                 "biallelic_snps_pooled_fraction": p_b, "biallelic_snps_dispersion_chi2_per_df": r_b, "biallelic_snps_dispersion_p": pv_b,
                 "autosome_biallelic_dispersion_chi2_per_df": r_a, "SD_fraction_biallelic_snps": b.frac.std()})
T2 = pd.DataFrame(rows); T2.round(4).to_csv(os.path.join(a.tables_dir, "heterogeneity_per_line.tsv"), sep="\t", index=False)
print(T2.round(3).to_string(index=False), flush=True)
G = X[(X.klass == "X_subject") & X.line.isin(BILINES)].groupby(["gene_symbol", "line"]).frac.median().unstack("line")
G = G[G.notna().sum(axis=1) >= 2].reindex(columns=[l for l in order if l in BILINES])
cnt = G.notna().sum(axis=1)
conc_bi = ((G >= a.bi) | G.isna()).all(axis=1); conc_mo = ((G < a.bi) | G.isna()).all(axis=1)
Tg = G.copy(); Tg["n_lines_informative"] = cnt; Tg["pattern"] = np.where(conc_bi, "biallelic in all", np.where(conc_mo, "below 0.10 in all", "discordant"))
pos_gene = X.groupby("gene_symbol").pos.median(); Tg["pos_Mb"] = (Tg.index.map(pos_gene) / 1e6).round(1); Tg = Tg.sort_values("pos_Mb")
Tg.round(3).to_csv(os.path.join(a.tables_dir, "biallelic_genes_shared_between_lines.tsv"), sep="\t")
print("genes (XCI-subject) informative in >=2 of the %d biallelic-expression lines: %d -> %s" % (len(BILINES), len(Tg), Tg.pattern.value_counts().to_dict()), flush=True)
# pairwise concordance of the biallelic call on co-informative genes
pr = []
for l1, l2 in itertools.combinations([c for c in G.columns], 2):
    both = G[[l1, l2]].dropna(); pr.append({"line_1": l1, "line_2": l2, "genes_informative_in_both": len(both), "biallelic_in_both": int(((both >= a.bi).all(axis=1)).sum()),
                                           "biallelic_in_one": int((((both >= a.bi).sum(axis=1)) == 1).sum()), "below_in_both": int(((both < a.bi).all(axis=1)).sum())})
pd.DataFrame(pr).to_csv(os.path.join(a.tables_dir, "biallelic_genes_pairwise_concordance.tsv"), sep="\t", index=False); print(pd.DataFrame(pr).to_string(index=False), flush=True)
fig, axes = plt.subplots(1, 2, figsize=(8.2, 4.3), gridspec_kw={"width_ratios": [1.3, 1], "wspace": .35})
ax = axes[0]; M = Tg[list(G.columns)].to_numpy(float)
im = ax.imshow(np.ma.masked_invalid(M), aspect="auto", cmap="viridis", vmin=0, vmax=.5); ax.set_xticks(range(M.shape[1])); ax.set_xticklabels([c.replace("HEL", "") for c in G.columns], rotation=45, ha="right", fontsize=7)
ax.set_yticks(range(len(Tg))); ax.set_yticklabels(Tg.index, fontsize=5.5); ax.set_title("XCI-subject genes informative in ≥ 2 lines", fontsize=8, loc="left")
fig.colorbar(im, ax=ax, fraction=.04).set_label("Median minor-allele fraction", fontsize=7); ax.text(-.25, 1.03, "A", transform=ax.transAxes, fontsize=11, fontweight="bold")
ax = axes[1]; vals = [X[(X.line == l) & (X.klass == "X_subject")].frac.to_numpy() for l in order]
rng = np.random.default_rng(3)
for i, (l, v) in enumerate(zip(order, vals)):
    ax.scatter(rng.uniform(-.25, .25, len(v)) + i, v, s=7, color="#2a78d6" if l in BILINES else "#999999", alpha=.7, lw=0)
    if len(v): ax.hlines(np.median(v), i - .35, i + .35, color=INK, lw=1.4)
ax.axhline(a.bi, color=MUTED, ls=":", lw=.7); ax.set_xticks(range(len(order))); ax.set_xticklabels([l.replace("HEL", "") for l in order], rotation=60, ha="right", fontsize=6.5)
ax.set_ylabel("Minor-allele fraction, XCI-subject X SNPs"); ax.text(-.2, 1.03, "B", transform=ax.transAxes, fontsize=11, fontweight="bold")
fig.savefig(os.path.join(a.fig_dir, "Figure_S4_biallelic_lines_heterogeneity.png"), bbox_inches="tight"); fig.savefig(os.path.join(a.fig_dir, "Figure_S4_biallelic_lines_heterogeneity.pdf"), bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- 3: sensitivity (depth >= 20, fraction >= 0.20) vs main
S = {}
for lab, f in (("main", "ase_per_line_summary"), ("depth20", "ase_per_line_summary_depth20"), ("frac020", "ase_per_line_summary_frac020")):
    S[lab] = pd.read_csv(os.path.join(a.tables_dir, f + ".tsv"), sep="\t", index_col=0)
Ts = pd.concat({lab: S[lab][["n_snps_X_subject", "pct_biallelic_X_subject", "median_minor_frac_X_subject", "n_snps_X_escape", "pct_biallelic_X_escape"]] for lab in S}, axis=1).loc[order]
Ts.round(2).to_csv(os.path.join(a.tables_dir, "sensitivity_per_line.tsv"), sep="\t")
tt = pd.read_csv(os.path.join(a.tables_dir, "ase_tests.tsv"), sep="\t"); tt = tt[tt.outcome == "pct_biallelic_X_subject"]
tt[["analysis", "depth_table", "n_lines", "spearman_rho_vs_log2XIST", "spearman_p", "2_eroded_diff_mean", "2_eroded_p_one_sided", "2_eroded_p_two_sided", "3_incl_borderline_diff_mean",
    "3_incl_borderline_p_one_sided", "3_incl_borderline_p_two_sided"]].round(4).to_csv(os.path.join(a.tables_dir, "sensitivity_tests.tsv"), sep="\t", index=False)
print(Ts.round(1).to_string(), flush=True); print(tt[["analysis", "depth_table", "spearman_rho_vs_log2XIST", "spearman_p", "2_eroded_p_one_sided", "3_incl_borderline_p_one_sided"]].round(3).to_string(index=False), flush=True)
print("done")
