#!/usr/bin/env python
"""
Release file: 09_XIST_allele_specific_expression/02_het_sites.py
Produces: per-line lists of heterozygous exonic SNPs of the donor (raw array genotypes, no imputation) on the non-PAR X chromosome and on the autosomes (positive control),
          with GRCh38 forward-strand alleles and the overlapping GENCODE gene(s), plus an aggregated filter cascade (counts only).
Input   : bgzipped VCF of the donors exported from the raw array (samples renamed to iPSC-line labels; chromosome names without 'chr'), GENCODE GTF, GRCh38 FASTA.
          Array alleles are on the array strand; they are oriented to the GRCh38 forward strand by comparison with the reference base
          (A/T and C/G SNPs need no orientation because the allele set is identical on both strands).
Filters : SNPs only; heterozygous call in the donor; X: outside PAR1/PAR2 and outside the XIST/TSIX locus (+/- margin); exonic (any GENCODE exon); reference base compatible with the array alleles.
Individual-level genotypes stay in --sites-dir (work files, not for release); --tables-dir receives counts only.
Usage   : python 02_het_sites.py --vcf donors.vcf.gz --gtf gencode.gtf --fasta genome.fa --sites-dir <dir> --tables-dir <dir>
Software: python (numpy, pandas), bcftools and samtools on the PATH.
"""
import argparse, collections, io, os, re, subprocess, sys
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--vcf", required=True); ap.add_argument("--gtf", required=True); ap.add_argument("--fasta", required=True)
ap.add_argument("--sites-dir", required=True); ap.add_argument("--tables-dir", required=True)
ap.add_argument("--xist-margin", type=int, default=10000, help="bp added on both sides of the XIST/TSIX locus")
a = ap.parse_args()
os.makedirs(a.sites_dir, exist_ok=True); os.makedirs(a.tables_dir, exist_ok=True)

PAR1 = (10001, 2781479); PAR2 = (155701383, 156030895)       # GRCh38 pseudo-autosomal regions of chrX (Ensembl/NCBI)
MHC = ("chr6", 28510120, 33480577)                            # extended MHC, left out of the autosomal control (mapping bias)
CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX"}
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}

def sh(cmd):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True).stdout

# ---------------------------------------------------------------- GTF: exons and XIST/TSIX locus
exons = collections.defaultdict(list); xt = []
with open(a.gtf) as f:
    for ln in f:
        if ln[0] == "#":
            continue
        c = ln.rstrip("\n").split("\t")
        if c[0] not in CHROMS:
            continue
        if c[2] == "exon":
            gid = re.search(r'gene_id "([^"]+)"', c[8]).group(1); gn = re.search(r'gene_name "([^"]+)"', c[8]); gt = re.search(r'gene_type "([^"]+)"', c[8])
            exons[c[0]].append((int(c[3]), int(c[4]), gid, gn.group(1) if gn else gid, gt.group(1) if gt else "NA"))
        elif c[2] == "gene" and c[0] == "chrX":
            gn = re.search(r'gene_name "([^"]+)"', c[8])
            if gn and gn.group(1) in ("XIST", "TSIX"):
                xt.append((int(c[3]), int(c[4])))
assert len(xt) == 2, xt
XLO, XHI = min(s for s, _ in xt) - a.xist_margin, max(e for _, e in xt) + a.xist_margin
print(f"XIST/TSIX exclusion window chrX:{XLO}-{XHI}; exons loaded: {sum(len(v) for v in exons.values()):,}", flush=True)
idx = {}
for c, v in exons.items():
    v.sort(); st = np.array([x[0] for x in v]); en = np.array([x[1] for x in v])
    idx[c] = (st, en, np.maximum.accumulate(en), v)

def genes_at(chrom, pos):
    st, en, cm, v = idx[chrom]; i = np.searchsorted(st, pos, side="right") - 1; out = {}
    while i >= 0 and cm[i] >= pos:
        if en[i] >= pos:
            out[v[i][2]] = (v[i][3], v[i][4])
        i -= 1
    return out

# ---------------------------------------------------------------- donor genotypes
samples = sh(f"bcftools query -l {a.vcf}").split()
txt = sh(f"bcftools query -f '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT[\\t%GT]\\n' {a.vcf}")
G = pd.read_csv(io.StringIO(txt), sep="\t", header=None, names=["chrom", "pos", "rsid", "ref_arr", "alt_arr"] + samples, dtype={"chrom": str})
G["chrom"] = "chr" + G["chrom"]
G = G[G.chrom.isin(CHROMS) & (G.ref_arr.str.len() == 1) & (G.alt_arr.str.len() == 1)].copy()
HET = {"0/1", "1/0", "0|1", "1|0"}
het = pd.DataFrame({s: G[s].isin(HET) for s in samples}); het.index = G.index
print(f"samples: {len(samples)}; QC-passing SNPs in the VCF: X {int((G.chrom == 'chrX').sum()):,}, autosomes {int((G.chrom != 'chrX').sum()):,}", flush=True)

# ---------------------------------------------------------------- masks and exon annotation (only SNPs that are heterozygous in at least one donor are annotated)
keep = het.any(axis=1); G = G[keep]; het = het[keep]
isX = G.chrom == "chrX"
inpar = isX & (((G.pos >= PAR1[0]) & (G.pos <= PAR1[1])) | ((G.pos >= PAR2[0]) & (G.pos <= PAR2[1])))
inxist = isX & (G.pos >= XLO) & (G.pos <= XHI)
inmhc = (G.chrom == MHC[0]) & (G.pos >= MHC[1]) & (G.pos <= MHC[2])
ok = ~inpar & ~inxist & ~inmhc
ann = {}
for i, (c, p) in zip(G.index[ok], zip(G.chrom[ok], G.pos[ok])):
    g = genes_at(c, int(p))
    if g:
        ann[i] = g
exonic = pd.Series(G.index.isin(list(ann)), index=G.index)
print(f"heterozygous in >=1 donor: {len(G):,}; masked (PAR {int(inpar.sum())}, XIST/TSIX {int(inxist.sum())}, MHC {int(inmhc.sum())}); exonic {int(exonic.sum()):,}", flush=True)

# ---------------------------------------------------------------- orientation to the GRCh38 forward strand
E = G[exonic].copy()
reg = "\n".join(f"{c}:{p}-{p}" for c, p in zip(E.chrom, E.pos)) + "\n"
open(os.path.join(a.sites_dir, "_regions.tmp"), "w").write(reg)
fa = sh(f"samtools faidx {a.fasta} -r {os.path.join(a.sites_dir, '_regions.tmp')}").split("\n")
refbase = {}
for h, s in zip(fa[0::2], fa[1::2]):
    c, r = h[1:].split(":"); refbase[(c, int(r.split("-")[0]))] = s.upper()
os.remove(os.path.join(a.sites_dir, "_regions.tmp"))
E["ref_fa"] = [refbase.get((c, int(p)), "N") for c, p in zip(E.chrom, E.pos)]
fwd = []; how = []
for ra, aa, rf in zip(E.ref_arr, E.alt_arr, E.ref_fa):
    s = {ra, aa}
    if rf in s:
        fwd.append(tuple(sorted(s))); how.append("direct")
    elif COMP.get(rf) in s:
        fwd.append(tuple(sorted(COMP[x] for x in s))); how.append("flipped")
    else:
        fwd.append(None); how.append("unresolved")
E["fwd"] = fwd; E["orient"] = how
print("orientation:", E.orient.value_counts().to_dict(), "(X:", E[E.chrom == "chrX"].orient.value_counts().to_dict(), ")", flush=True)
E = E[E.fwd.notna()]

# ---------------------------------------------------------------- per-line site lists and aggregated cascade
rows = []; hdr = ["chrom", "pos", "rsid", "allele_a", "allele_b", "ref_base", "gene_ids", "gene_names", "gene_types", "n_genes"]
for s in samples:
    gx = G[(G.chrom == "chrX") & het[s]]; ga = G[(G.chrom != "chrX") & het[s]]
    ex = E[(E.chrom == "chrX") & het.loc[E.index, s]]; ea = E[(E.chrom != "chrX") & het.loc[E.index, s]]
    res = {"line": s, "het_X_calls_QC_pass": len(gx), "het_X_outside_PAR_XIST": int((~inpar.loc[gx.index] & ~inxist.loc[gx.index]).sum()),
           "het_X_exonic": int((exonic.loc[gx.index]).sum()), "het_X_exonic_oriented": len(ex), "het_X_exonic_one_gene": 0,
           "het_autosomal_calls_QC_pass": len(ga), "het_autosomal_exonic_oriented": len(ea)}
    for tag, tab in (("X", ex), ("A", ea)):
        out = []
        for i, r in tab.iterrows():
            g = ann[i]
            out.append([r.chrom, int(r.pos), r.rsid, r.fwd[0], r.fwd[1], r.ref_fa, ",".join(g), ",".join(v[0] for v in g.values()), ",".join(v[1] for v in g.values()), len(g)])
        d = pd.DataFrame(out, columns=hdr).sort_values(["chrom", "pos"])
        d.to_csv(os.path.join(a.sites_dir, f"{s}.{tag}.sites.tsv"), sep="\t", index=False)
        d[["chrom", "pos"]].to_csv(os.path.join(a.sites_dir, f"{s}.{tag}.regions"), sep="\t", index=False, header=False)
        if tag == "X":
            res["het_X_exonic_one_gene"] = int((d.n_genes == 1).sum())
    rows.append(res)
casc = pd.DataFrame(rows)
casc.to_csv(os.path.join(a.tables_dir, "x_het_snp_cascade.tsv"), sep="\t", index=False)
print(casc.to_string(index=False), flush=True)
open(os.path.join(a.sites_dir, "lines.txt"), "w").write("\n".join(samples) + "\n")
