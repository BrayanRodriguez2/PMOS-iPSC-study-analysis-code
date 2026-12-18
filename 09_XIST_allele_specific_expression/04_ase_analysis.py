#!/usr/bin/env python
"""
Release file: 09_XIST_allele_specific_expression/04_ase_analysis.py
Produces: allele-specific expression (ASE) of the X chromosome per iPSC line, to test whether the lines with low XIST (HEL349.4, HEL361.2; HEL363.2 borderline) express X-linked
          genes from both alleles (loss of X-chromosome inactivation, XCI), against lines with normal XIST. Clonal lines with intact XCI are expected to be monoallelic at heterozygous
          X SNPs; eroded lines biallelic. Positive control: heterozygous exonic autosomal SNPs of the same line (expected ~0.5).
Inputs  : per-line SNP lists (02_het_sites.py), allele counts (03_ase_counts.sbatch), normalised reverse-stranded counts (symbols x lines; XIST), optional XCI-status table.
Rules   : informative SNP = reads of the two donor alleles >= 10 (sensitivity 20); SNPs with > 5 % reads of a third allele are dropped; minor-allele fraction = minor / (a + b).
          Biallelic = fraction >= 0.10 (sensitivity 0.20), or one-sided exact binomial test of the minor-allele count against an error rate of 0.02 (BH q < 0.05 within line and class).
          Main analysis = X SNPs in genes not annotated as escaping XCI (escape and variable-escape genes are analysed separately).
Statistics: Spearman (log2 XIST vs % biallelic X SNPs, across lines); exact permutation test of eroded vs other lines (difference of means over all assignments, one-sided).
Outputs : <tables-dir>/ase_per_line_summary.tsv, ase_tests.tsv, ase_gene_level_summary.tsv (aggregated, no genotypes); <internal-dir>/snp_level_counts.tsv.gz (SNP-level, donor genotypes are implied: NOT for release);
          <fig-dir>/Figure_XIST_ASE.png/.pdf
Usage   : python 04_ase_analysis.py --sites-dir S --counts-dir C --xist-norm norm_counts_symbol.tsv.gz --meta donor_meta.tsv --tables-dir T --internal-dir I --fig-dir F [--xci-status status.tsv] [--lowlevel-lines HELxxx.y]
Software: python (numpy, pandas, scipy, matplotlib)
"""
import argparse, itertools, os, re
import numpy as np, pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ap = argparse.ArgumentParser()
ap.add_argument("--sites-dir", required=True); ap.add_argument("--counts-dir", required=True); ap.add_argument("--xist-norm", required=True); ap.add_argument("--meta", required=True)
ap.add_argument("--tables-dir", required=True); ap.add_argument("--internal-dir", required=True); ap.add_argument("--fig-dir", required=True)
ap.add_argument("--xci-status", default=None, help="TSV with columns gene_id (Ensembl, version optional), gene_name, status (Escape / Variable / Inactive)")
ap.add_argument("--lowlevel-lines", default="", help="comma-separated lines with a low-level contamination estimate (sensitivity analysis)")
ap.add_argument("--min-depth", type=int, default=10); ap.add_argument("--min-depth-sens", type=int, default=20)
ap.add_argument("--frac", type=float, default=0.10); ap.add_argument("--frac-sens", type=float, default=0.20); ap.add_argument("--err", type=float, default=0.02)
a = ap.parse_args()
for d in (a.tables_dir, a.internal_dir, a.fig_dir):
    os.makedirs(d, exist_ok=True)
ERODED2 = ["HEL349.4", "HEL361.2"]; BORDER = ["HEL363.2"]; LOWLEVEL = [x for x in a.lowlevel_lines.split(",") if x]
XIST_CUT = 8.0

def bh(p):
    p = np.asarray(p, float); n = len(p)
    if n == 0:
        return p
    o = np.argsort(p); q = p[o] * n / np.arange(1, n + 1); q = np.minimum.accumulate(q[::-1])[::-1]; out = np.empty(n); out[o] = np.minimum(q, 1); return out

lines = [l.strip() for l in open(os.path.join(a.sites_dir, "lines.txt")) if l.strip()]
meta = pd.read_csv(a.meta, sep="\t", index_col=0)
group = {l: ("PMOS" if str(meta.loc[l, "group"]).upper() in ("PMOS", "PCOS") else "control") for l in lines}
N = pd.read_csv(a.xist_norm, sep="\t", index_col=0)
xist = np.log2(N.loc["XIST", lines].astype(float) + 1); xist_all = np.log2(N.loc["XIST"].astype(float) + 1)
assert set(xist_all.index[xist_all < XIST_CUT]) == set(ERODED2), xist_all[xist_all < XIST_CUT]

# ---------------------------------------------------------------- XCI status
status = None
if a.xci_status:
    st = pd.read_csv(a.xci_status, sep="\t"); st["gene_id"] = st["gene_id"].astype(str).str.replace(r"\.\d+$", "", regex=True)
    status = st
def gene_class(ids, names):
    if status is None:
        return "unclassified"
    cl = set()
    for gi, gn in zip(ids.split(","), names.split(",")):
        r = status[status.gene_id == gi.split(".")[0]]
        if r.empty:
            r = status[status.gene_name == gn]
        cl.add(r.status.iloc[0].lower() if not r.empty else "not_listed")
    return ",".join(sorted(cl))

# ---------------------------------------------------------------- allele counts per SNP
def read_counts(line, tag):
    sites = pd.read_csv(os.path.join(a.sites_dir, f"{line}.{tag}.sites.tsv"), sep="\t", dtype={"chrom": str})
    cf = os.path.join(a.counts_dir, f"{line}.{tag}.counts.tsv")
    rows = []
    if os.path.getsize(cf) > 0:
        for ln in open(cf):
            c = ln.rstrip("\n").split("\t"); al = [c[2]] + [x for x in c[3].split(",")]; ad = [int(x) if x != "." else 0 for x in c[4].split(",")]
            d = {x: y for x, y in zip(al, ad) if x != "<*>"}
            rows.append((c[0], int(c[1]), d))
    cnt = {(c, p): d for c, p, d in rows}
    out = []
    for r in sites.itertuples():
        d = cnt.get((r.chrom, r.pos))
        if d is None:
            ca = cb = oth = 0
        else:
            ca = d.get(r.allele_a, 0); cb = d.get(r.allele_b, 0); oth = sum(v for k, v in d.items() if k not in (r.allele_a, r.allele_b))
        out.append((ca, cb, oth))
    sites[["count_a", "count_b", "count_other"]] = out
    sites["n"] = sites.count_a + sites.count_b
    sites["count_ref"] = np.where(sites.ref_base == sites.allele_a, sites.count_a, sites.count_b)
    sites["minor"] = np.minimum(sites.count_a, sites.count_b)
    sites["frac"] = np.where(sites.n > 0, sites.minor / sites.n.where(sites.n > 0, 1), np.nan)
    sites["other_frac"] = sites.count_other / (sites.n + sites.count_other).where((sites.n + sites.count_other) > 0, 1)
    sites["line"] = line; sites["tag"] = tag
    return sites

allr = []
for l in lines:
    for tag in ("X", "A"):
        allr.append(read_counts(l, tag))
D = pd.concat(allr, ignore_index=True)
D["xci_class"] = [gene_class(i, n) if t == "X" else "autosomal" for i, n, t in zip(D.gene_ids, D.gene_names, D.tag)]
#   X_subject = gene reported as inactive (main analysis); X_escape / X_variable_escape = reported escape / variable escape; X_unlisted = gene absent from the reference list (analysed apart;
#   'X_nonescape' = X_subject + X_unlisted is reported as sensitivity). Genes with SNPs overlapping several genes were already removed (ambiguous_gene).
D["klass"] = np.where(D.tag == "A", "autosome", np.where(D.xci_class.str.contains("variable"), "X_variable_escape", np.where(D.xci_class.str.contains("escape"), "X_escape",
             np.where(D.xci_class.str.contains("inactive"), "X_subject", "X_unlisted"))))
if status is None:
    D.loc[D.tag == "X", "klass"] = "X_subject"        # no status table: every X SNP is analysed together (reported as such)
KGROUPS = {"X_subject": ["X_subject"], "X_escape": ["X_escape"], "X_variable": ["X_variable_escape"], "X_unlisted": ["X_unlisted"], "X_nonescape": ["X_subject", "X_unlisted"], "autosome": ["autosome"]}
D["gene_symbol"] = D.gene_names.str.split(",").str[0]
D["ambiguous_gene"] = D.n_genes > 1
D["third_allele_flag"] = D.other_frac > 0.05
D.to_csv(os.path.join(a.internal_dir, "snp_level_counts.tsv.gz"), sep="\t", index=False)

def informative(d, depth):
    return d[(d.n >= depth) & ~d.third_allele_flag & ~d.ambiguous_gene]

def biallelic_flags(d, f):
    return (d.frac >= f)

def binom_flags(d):
    p = np.array([stats.binomtest(int(m), int(n), a.err, alternative="greater").pvalue for m, n in zip(d.minor, d.n)])
    return bh(p) < 0.05

# ---------------------------------------------------------------- per-line summary
cascade = pd.read_csv(os.path.join(a.tables_dir, "x_het_snp_cascade.tsv"), sep="\t").set_index("line")     # written by 01_x_het_sites.sbatch into the same tables directory
def summarise(line, depth, frac, subset=None):
    d = D[(D.line == line)]
    res = {"line": line, "group": group[line], "log2_XIST_stranded": round(float(xist[line]), 2),
           "XIST_class": "eroded" if line in ERODED2 else ("borderline" if line in BORDER else "normal")}
    for lab, ks in KGROUPS.items():
        dd = informative(d[d.klass.isin(ks)], depth)
        res[f"n_snps_{lab}"] = len(dd)
        res[f"median_minor_frac_{lab}"] = float(np.median(dd.frac)) if len(dd) else np.nan
        res[f"pct_biallelic_{lab}"] = 100 * float(biallelic_flags(dd, frac).mean()) if len(dd) else np.nan
        res[f"ref_fraction_{lab}"] = float(dd.count_ref.sum() / dd.n.sum()) if len(dd) else np.nan
        if lab in ("X_subject", "X_nonescape", "autosome"):
            res[f"pct_biallelic_binom_{lab}"] = 100 * float(binom_flags(dd).mean()) if len(dd) else np.nan
        if lab in ("X_subject", "X_nonescape"):
            g = dd.groupby("gene_symbol").frac.median(); res[f"n_genes_{lab}"] = len(g); res[f"pct_genes_biallelic_{lab}"] = 100 * float((g >= frac).mean()) if len(g) else np.nan
    res["n_het_X_exonic_oriented"] = int(cascade.loc[line, "het_X_exonic_oriented"]) if line in cascade.index else np.nan
    return res

main = pd.DataFrame([summarise(l, a.min_depth, a.frac) for l in lines]).set_index("line").loc[sorted(lines, key=lambda l: xist[l])]
sens20 = pd.DataFrame([summarise(l, a.min_depth_sens, a.frac) for l in lines]).set_index("line").loc[main.index]
sensf20 = pd.DataFrame([summarise(l, a.min_depth, a.frac_sens) for l in lines]).set_index("line").loc[main.index]
main.round(4).to_csv(os.path.join(a.tables_dir, "ase_per_line_summary.tsv"), sep="\t")
sens20.round(4).to_csv(os.path.join(a.tables_dir, "ase_per_line_summary_depth20.tsv"), sep="\t")
sensf20.round(4).to_csv(os.path.join(a.tables_dir, "ase_per_line_summary_frac020.tsv"), sep="\t")
print(main[["group", "log2_XIST_stranded", "XIST_class", "n_het_X_exonic_oriented", "n_snps_X_subject", "n_snps_X_escape", "n_snps_X_variable", "n_snps_X_unlisted", "n_snps_autosome", "pct_biallelic_X_subject",
            "median_minor_frac_X_subject", "pct_biallelic_X_escape", "pct_biallelic_X_nonescape", "median_minor_frac_autosome", "ref_fraction_autosome", "ref_fraction_X_subject"]].round(3).to_string(), flush=True)
low = main.index[main.n_snps_X_subject < 5].tolist()
print("LINES WITH < 5 INFORMATIVE XCI-SUBJECT X SNPs:", low if low else "none", flush=True)

# ---------------------------------------------------------------- tests
def exact_perm(values, eroded):
    v = pd.Series(values).dropna(); idx = list(v.index); k = sum(1 for l in eroded if l in v.index)
    if k == 0 or k == len(idx):
        return dict(n=len(idx), k=k, splits=np.nan, obs_diff=np.nan, p_one_sided=np.nan, p_two_sided=np.nan)
    obs = v[[l for l in eroded if l in v.index]].mean() - v[[l for l in idx if l not in eroded]].mean(); cnt1 = cnt2 = tot = 0
    for c in itertools.combinations(idx, k):
        rest = [l for l in idx if l not in c]; dlt = v[list(c)].mean() - v[rest].mean(); tot += 1; cnt1 += dlt >= obs - 1e-12; cnt2 += abs(dlt) >= abs(obs) - 1e-12
    return dict(n=len(idx), k=k, splits=tot, obs_diff=obs, p_one_sided=cnt1 / tot, p_two_sided=cnt2 / tot)

rows = []
def add_tests(tabname, tab, outcome, label, excl=()):
    t = tab.drop(index=[x for x in excl if x in tab.index])
    v = t[outcome]; x = t["log2_XIST_stranded"]; ok = v.notna()
    if ok.sum() >= 4:
        rho, p = stats.spearmanr(x[ok], v[ok])
    else:
        rho = p = np.nan
    r = dict(analysis=label, outcome=outcome, depth_table=tabname, lines_excluded=",".join(excl) if excl else "none", n_lines=int(ok.sum()), spearman_rho_vs_log2XIST=rho, spearman_p=p)
    for nm, er in (("2_eroded", ERODED2), ("3_incl_borderline", ERODED2 + BORDER)):
        e = exact_perm(v[ok], er); r.update({f"{nm}_k": e["k"], f"{nm}_splits": e["splits"], f"{nm}_diff_mean": e["obs_diff"], f"{nm}_p_one_sided": e["p_one_sided"], f"{nm}_p_two_sided": e["p_two_sided"]})
    rows.append(r)
for tabname, tab in (("depth10_frac0.10", main), ("depth20_frac0.10", sens20), ("depth10_frac0.20", sensf20)):
    for outcome in ("pct_biallelic_X_subject", "median_minor_frac_X_subject", "pct_genes_biallelic_X_subject", "pct_biallelic_binom_X_subject",
                    "pct_biallelic_X_nonescape", "median_minor_frac_X_nonescape", "pct_biallelic_X_escape"):
        add_tests(tabname, tab, outcome, "main (all genotyped lines)")
        if LOWLEVEL:
            add_tests(tabname, tab, outcome, "without low-level-contamination line(s)", excl=LOWLEVEL)
for outcome in ("pct_biallelic_autosome", "median_minor_frac_autosome"):
    add_tests("depth10_frac0.10", main, outcome, "autosomal control")
T = pd.DataFrame(rows); T.to_csv(os.path.join(a.tables_dir, "ase_tests.tsv"), sep="\t", index=False, float_format="%.5g")
print(T[T.depth_table == "depth10_frac0.10"][["analysis", "outcome", "n_lines", "spearman_rho_vs_log2XIST", "spearman_p", "2_eroded_diff_mean", "2_eroded_splits", "2_eroded_p_one_sided", "3_incl_borderline_p_one_sided"]].round(4).to_string(), flush=True)

# gene-level (aggregated) summary for the X: genes with informative SNPs, number of lines, median fraction in eroded vs other lines
ga = D[(D.tag == "X")].copy(); ga = informative(ga, a.min_depth)
gg = ga.groupby(["gene_symbol", "klass"]).apply(lambda g: pd.Series({"n_snps": len(g), "n_lines": g.line.nunique(),
        "median_frac_eroded_lines": g[g.line.isin(ERODED2)].frac.median(), "median_frac_other_lines": g[~g.line.isin(ERODED2 + BORDER)].frac.median(),
        "n_lines_eroded": g[g.line.isin(ERODED2)].line.nunique(), "n_lines_other": g[~g.line.isin(ERODED2 + BORDER)].line.nunique()}), include_groups=False).reset_index()
gg.round(4).to_csv(os.path.join(a.tables_dir, "ase_gene_level_summary.tsv"), sep="\t", index=False)

# ---------------------------------------------------------------- figure
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "axes.edgecolor": "#555", "axes.labelcolor": "#222", "xtick.color": "#444", "ytick.color": "#444", "axes.titlesize": 9, "axes.titleweight": "bold", "savefig.dpi": 300, "pdf.fonttype": 42})
C = {"PMOS": "#eb6834", "control": "#2a78d6"}; INK = "#222"; MUTED = "#888"
def lab(ax, s, x=-0.1): ax.text(x, 1.06, s, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom")
order = list(main.index); pos = {l: i for i, l in enumerate(order)}; rng = np.random.default_rng(7)
fig = plt.figure(figsize=(7.6, 7.2)); gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], wspace=.32, hspace=.55)
ax = fig.add_subplot(gs[0, :])
for l in order:
    d = informative(D[(D.line == l) & (D.tag == "X")], a.min_depth); x0 = pos[l]
    for k, mk in (("X_subject", "o"), ("X_unlisted", "o"), ("X_variable_escape", "s"), ("X_escape", "D")):
        dd = d[d.klass == k]; filled = k == "X_subject"
        ax.scatter(x0 + rng.uniform(-.28, .28, len(dd)), dd.frac, s=9 if k in ("X_subject", "X_unlisted") else 14, marker=mk, facecolor=C[group[l]] if filled else "none",
                   edgecolor="none" if filled else (MUTED if k == "X_unlisted" else C[group[l]]), alpha=.6 if filled else .9, lw=.7)
    m = main.loc[l, "median_minor_frac_X_subject"]
    if np.isfinite(m): ax.hlines(m, x0 - .35, x0 + .35, color=INK, lw=1.6, zorder=4)
    if l in ERODED2 + BORDER: ax.axvspan(x0 - .5, x0 + .5, color="#f0f0f0", zorder=0)
ax.axhline(a.frac, color=MUTED, ls=":", lw=.8); ax.text(len(order) - .45, a.frac + .012, f"biallelic ≥ {a.frac:.2f}", ha="right", fontsize=6.2, color=MUTED)
ax.set_xticks(range(len(order))); ax.set_xticklabels([f"{l.replace('HEL', '')}\n{xist[l]:.1f}" for l in order], fontsize=6.4)
ax.set_xlabel("iPSC line (HEL...) and log2 XIST (reverse-stranded), ordered by XIST", fontsize=7); ax.set_ylabel("Minor-allele fraction per X SNP"); ax.set_ylim(-.02, .60); ax.set_yticks([0, .1, .2, .3, .4, .5])
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=C["control"], label="Control", ms=4), Line2D([], [], marker="o", ls="", color=C["PMOS"], label="PMOS", ms=4),
                   Line2D([], [], marker="D", ls="", mfc="none", mec=MUTED, label="Escape gene", ms=4), Line2D([], [], marker="s", ls="", mfc="none", mec=MUTED, label="Variable escape", ms=4),
                   Line2D([], [], marker="o", ls="", mfc="none", mec=MUTED, label="Not in list", ms=3.5), Line2D([], [], color=INK, lw=1.6, label="Median (XCI-subject SNPs)")], frameon=False, fontsize=6, ncol=7, loc="upper left", columnspacing=1.0, handletextpad=.3)
ax.set_title("X-linked SNPs: low XIST lines shaded", fontsize=8, fontweight="normal", color="#444", loc="right"); lab(ax, "A", -.05)
ax = fig.add_subplot(gs[1, 0]); xs_, ys_ = [], []
for l in order:
    d = informative(D[(D.line == l) & (D.tag == "A")], a.min_depth)
    if len(d):
        bp = ax.boxplot(d.frac, positions=[pos[l]], widths=.6, showfliers=False, patch_artist=True, medianprops=dict(color=INK, lw=1), whiskerprops=dict(lw=.6), capprops=dict(lw=.6), boxprops=dict(lw=.6))
        bp["boxes"][0].set_facecolor(C[group[l]]); bp["boxes"][0].set_alpha(.45)
ax.axhline(.5, color=MUTED, ls=":", lw=.8); ax.set_xticks(range(len(order))); ax.set_xticklabels([l.replace("HEL", "") for l in order], rotation=60, ha="right", fontsize=6.2)
ax.set_ylabel("Minor-allele fraction, autosomal het SNPs"); ax.set_ylim(0, .52); ax.set_title("Positive control (autosomes)", fontsize=8, fontweight="normal", color="#444", loc="left"); lab(ax, "B")
ax = fig.add_subplot(gs[1, 1]); v = main["pct_biallelic_X_subject"]
for l in order:
    ax.scatter(xist[l], v[l], s=34, marker="s" if group[l] == "control" else "o", color=C[group[l]], edgecolor="white", lw=.6, zorder=3)
    if l in ERODED2 + BORDER: ax.annotate(l.replace("HEL", ""), (xist[l], v[l]), textcoords="offset points", xytext=(5, 3), fontsize=6)
ok = v.notna(); xv = xist.loc[v.index]; rho, pv = stats.spearmanr(xv[ok], v[ok]);       # same line order for both vectors ax.axvline(XIST_CUT, color=MUTED, ls=":", lw=.8)
ax.set_xlabel("XIST, log2(normalised count + 1)"); ax.set_ylabel(f"% biallelic X SNPs (fraction ≥ {a.frac:.2f})")
ax.set_title(f"Spearman ρ = {rho:.2f}, p = {pv:.3f} (n = {int(ok.sum())} lines)", fontsize=7, fontweight="normal", color="#444"); lab(ax, "C")
fig.savefig(os.path.join(a.fig_dir, "Figure_XIST_ASE.png"), bbox_inches="tight"); fig.savefig(os.path.join(a.fig_dir, "Figure_XIST_ASE.pdf"), bbox_inches="tight"); plt.close(fig)
print("figure saved")
