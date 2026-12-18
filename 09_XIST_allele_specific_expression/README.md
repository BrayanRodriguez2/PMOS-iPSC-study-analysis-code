# 09_XIST_allele_specific_expression: allele-specific expression of the X chromosome (XCI erosion)

Added in v1.1.0.

## Question

Do the iPSC lines with low XIST expression (HEL349.4 and HEL361.2; HEL363.2 borderline) express X-linked genes that are normally subject to X-chromosome inactivation (XCI) from both alleles (erosion of XCI), compared with lines with normal XIST? The same pipeline is run on heterozygous autosomal SNPs as a positive control, and follow-up checks ask whether monoallelic or biallelic X expression could be explained by loss of heterozygosity (LOH) of the X, by the quality of the donor array calls, or by a mixture of cell populations.

Main result (details in `results/09_XIST_allele_specific_expression/`): across the 12 genotyped lines, the share of biallelic SNPs in XCI-subject genes is not higher in the XIST-low lines (Spearman rho = 0.44, p = 0.16 with log2 XIST; exact permutation test, two eroded lines vs the other ten, one-sided p = 0.91). XIST loss is therefore not accompanied by detectable reactivation of the inactive X.

## Manuscript

Additional file 1, **Table S19** (XIST allele-specific expression) = `results/09_XIST_allele_specific_expression/ase_per_line_summary.tsv`, `ase_tests.tsv` and `sensitivity_tests.tsv`. `heterogeneity_per_line.tsv` (homogeneity of the minor-allele fraction within lines) is supplementary detail. Figures written by the scripts (`Figure_XIST_ASE`, `Figure_S1`-`Figure_S4`, one panel per line) are not included in this repository.

## Inputs (not included: controlled access or third-party data)

| Input | Variable / argument | Source |
|---|---|---|
| Raw array genotypes of the donors (PLINK, GRCh38, `b38`), samples renamed to iPSC lines | `PROJECT_DIR/PRS/genotypes/plink_bin/b38` | project data (see `01_genotype_QC/`) |
| Table iPSC line <-> array sample ID (no header) | `LINE_DONOR_MAP` | held by the data owners |
| Array sample IDs with contaminated DNA (not genotyped here) | `CONTAMINATED_SAMPLE_IDS` | `02_contamination_identity/` |
| STAR alignments of the RNA-seq data (GRCh38 + GENCODE v50, single-end, reverse-stranded) | `PROJECT_DIR/PRS/rnaseq/star/<folder>/<folder>.bam` | `02_contamination_identity/06_star_align.sbatch` |
| Table folder name <-> iPSC line (header; columns 1 and 2) | `RNA_SAMPLES_TSV` | project data |
| Normalised reverse-stranded counts (symbols x lines), used for XIST and the X dosage proxy | `XIST_NORM_COUNTS` | `06_RNAseq_counts_and_DE_validation/03_counts_qc_norm.py` |
| Line metadata (first column = line, column `group`) | `LINE_META_TSV` | project data |
| Lines with a low-level contamination estimate (sensitivity analysis, optional) | `LOWLEVEL_LINES` | `02_contamination_identity/` |
| Per-sample intensity table of the contamination diagnostic (columns `IID`, `chip_position`) and Illumina GTC files | `SAMPLE_INTENSITY_METRICS`, `PROJECT_DIR/PRS/intensity/` | `02_contamination_identity/` |
| XCI status per gene | `XCI_STATUS_TSV` | built by `00_make_xci_status_table.py` (below) |
| GRCh38 FASTA and GENCODE v50 GTF | `PROJECT_DIR/PRS/reference/star_gencode_v50/` | see the main README |

**XCI status table (third-party data, download it yourself).** Tukiainen S. et al. (2017) Landscape of X chromosome inactivation across human tissues. *Nature* 550:244-248, https://doi.org/10.1038/nature24265. Supplementary Table 1 (`Suppl.Table.1.xlsx`, inside `41586_2017_BFnature24265_MOESM3_ESM.zip`, available from the article page on nature.com; column "Combined XCI status": 431 inactive, 101 variable-escape and 99 escape genes; GENCODE v19). Convert it with
`python 00_make_xci_status_table.py --xlsx Suppl.Table.1.xlsx --out xci_status.tsv` and set `XCI_STATUS_TSV` to the output file.

## Run order

All steps use the variables of `config/config.example.sh` (copy it to `config/config.sh`, edit, `source` it; create `logs/`). Individual-level files stay in `PROJECT_DIR/PRS/XIST_ASE/work` and `.../results/internal` and must not be shared; only aggregated tables (`.../results/tables`) are shareable.

| Step | Script | What it does |
|---|---|---|
| 0 | `00_make_xci_status_table.py` | XCI status table from Tukiainen et al. 2017 (local, once) |
| 1 | `01_x_het_sites.sbatch` + `02_het_sites.py` | Heterozygous exonic SNPs of each donor (non-PAR X without the XIST/TSIX locus, and autosomes without the MHC) from the raw array genotypes, oriented to the GRCh38 forward strand |
| 2 | `03_ase_counts.sbatch` (array job, one task per line) | Allele counts at those SNPs from the existing STAR alignments (unique reads, base quality >= 20) |
| 3 | `05_ase_analysis.sbatch` + `04_ase_analysis.py` | Per-line ASE summaries, Spearman and exact permutation tests, sensitivity analyses (depth >= 20; fraction >= 0.20), figure |
| 4 | `06_array_x_quality.sbatch` + `06_array_x_quality.py` | Quality of the donors' array calls on the X (BAF, LRR, GenTrain, homozygous runs) |
| 5 | `07_loh_and_heterogeneity.sbatch` + `07_loh_and_heterogeneity.py` | X position of the minor-allele fraction, expressed allele, autosomal LOH screen, X dosage proxy, homogeneity within lines, sensitivity comparison |
| 6 | `08_heterogeneity_HEL363.sbatch` + `08_heterogeneity_HEL363.py` | Dispersion (Cochran chi-square / df) of the minor-allele fraction for HEL363.2 and reference lines, with the method and thresholds of step 5, plus the same statistic on all XCI-subject SNPs |

Definitions: informative SNP = at least 10 reads in the two donor alleles (sensitivity 20), SNPs with more than 5 % of reads from a third allele are dropped; biallelic = minor-allele fraction >= 0.10 (sensitivity 0.20); main analysis = SNPs in genes classified as inactive (subject to XCI); escape, variable-escape and unlisted genes are analysed separately. Lines whose array DNA is contaminated are not genotyped (their heterozygous calls would be false, and RNA-based genotyping is not valid on the X, where monoallelic expression looks like homozygosity).

## Software

bcftools 1.25 and samtools 1.25 (`envs/environment_rnaseq.yml`), PLINK 2.0.0-a.7.13 (`envs/environment_prs.yml`, used in step 1), Python with NumPy, pandas, SciPy and Matplotlib as pinned in `envs/environment_rnaseq.yml`, STAR 2.7.10b for the alignments.

## Not included

SNP-level allele counts, heterozygous-site lists, per-window heterozygosity densities and per-line array-quality tables are derived from individual genotypes and are not released (`internal/` and `work/` of the working directory), nor are the figures. The scripts write them locally.

## Limitations

Few informative SNPs per line (15-34 in XCI-subject genes), two XIST-low lines plus one borderline line, no WASP filtering of the alignments (mapping bias is assessed with the reference-allele fraction at autosomal SNPs), no phased X (the expressed haplotype cannot be identified), and XCI status taken from tissues (Tukiainen et al. 2017), not from iPSCs.
