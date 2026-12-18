# 10_HipSci_eQTL_pQTL_lookup: PMOS lead variants in the HipSci iPSC eQTL and pQTL results

Added in v1.1.0.

## Question

Is the risk allele of each of the 29 PMOS lead variants (Moolhuijsen et al. 2026, Supplementary Table 2) associated with the mRNA level (eQTL) or the protein abundance (pQTL) of its candidate genes (consensus gene table, Table S7a of the manuscript: 33 locus-gene pairs) in human iPSCs? Only the existing, complete cis-eQTL and cis-pQTL summary statistics of the HipSci resource are matched: **no new QTLs are computed and no other genes are analysed**.

Result (details in the README sheet of the Excel table): 14 of the 33 pairs can be tested for eQTL and 11 genes for pQTL (the remaining genes are not quantified in HipSci iPSCs, or neither the lead variant nor a proxy with r2 >= 0.8 is available); none is associated at FDR < 0.05 (smallest FDR 0.117 for eQTL and 0.669 for pQTL). Several candidate genes have their own cis-QTL in iPSCs, but driven by variants that are independent of the PMOS lead variant (`gene_own_lead_qtl_vs_prs_snp.tsv`).

## Manuscript

Supplementary table of the HipSci lookup: `results/10_HipSci_eQTL_pQTL_lookup/HipSci_QTL_lookup_29_PRS_SNPs.xlsx` (sheets eQTL, pQTL, README; the table number is assigned in the manuscript). The rs853854 (MAPRE1) rows are flagged "direction ambiguous": the variant is palindromic (A/T) with a risk-allele frequency of about 0.5, so neither the alleles nor the allele frequency resolve the strand and the sign of the beta cannot be interpreted; beta, P and FDR are reported unchanged.

## External data (third party; downloaded by the scripts, not included)

| Data | Source | Version / identifier | Script |
|---|---|---|---|
| HipSci cis-eQTL results (gene level, 202 lines, GRCh37), file `hipsci_mrna_gene_level_eqtl_genome.h5.zip` (336,161,297 B; md5 eca02b74b71881b128bff7e3c94ef8fa) | Mirauta B.A. et al. (2020) Population-scale proteome variation in human induced pluripotent stem cells. *eLife* 9:e57390, https://doi.org/10.7554/eLife.57390. Figshare "hipsci_eqtls_202_lines" | https://doi.org/10.6084/m9.figshare.12608168.v2 (file id 23656979); Figshare project 84233 | `01_download.sh` |
| HipSci cis-pQTL results (protein level, GRCh37), file `hipsci_protein_qtl_genome.h5.zip` (221,321,543 B; md5 44cc231224afd7e2d1b59392215dd2a0) | same article; Figshare "hipsci_pqtls" | https://doi.org/10.6084/m9.figshare.12608027.v2 (file id 23655848) | `01_download.sh` |
| eQTL Catalogue release 8, HipSci dataset QTS000016, "ge" study QTD000361 (nominal and permutation results; beta = ALT allele, GRCh38; about 4.1 GB) | Kerimov N. et al. (2021) *Nat Genet* 53:1290-1299, https://doi.org/10.1038/s41588-021-00924-w; Kerimov N. et al. (2023) *PLoS Genet* 19:e1010932, https://doi.org/10.1371/journal.pgen.1010932 | `ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/QTS000016/QTD000361/` | `04_download_external.sbatch` |
| 1000 Genomes phase 3, release 20130502, GRCh37, European samples (n = 503) | The 1000 Genomes Project Consortium (2015) *Nature* 526:68-74, https://doi.org/10.1038/nature15393 | `ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/` (sample panel `integrated_call_samples_v3.20130502.ALL.panel`); only +-500 kb windows around the 29 variants are read, over HTTPS | `04_...`, `06_extract_1kg.sbatch` |
| UCSC liftOver chain hg19ToHg38 | UCSC Genome Browser | `hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz` | `04_download_external.sbatch` |
| GENCODE annotation (symbol to Ensembl gene ID; v50 used) | GENCODE | see the main README | variable `GTF` |
| Lead variants and consensus genes | tables of this repository (`results/05_PRS/grs29_orientation.tsv`, `results/08_preprint_tasks/s7a_vs_moolhuijsen_genes.tsv`) | - | `00_build_ref_tables.py` |

HipSci donors and lines: Kilpinen H. et al. (2017) *Nature* 546:370-375, https://doi.org/10.1038/nature22403.

## Run order

Working directory `HIPSCI_DIR` (default `${PROJECT_DIR}/HipSci_QTL`) with sub-folders `raw/`, `raw_ext/`, `ref/`, `ld/`, `work/`, `tables/` created by the scripts. Variables are in `config/config.example.sh` (`HIPSCI_DIR`, `HIPSCI_PYLIB`, `GTF`); create `logs/` before submitting.

| Step | Script | What it does |
|---|---|---|
| 0 | `00_build_ref_tables.py` | `ref/lead_snps_29.tsv` and `ref/candidate_genes_33.tsv` from tables of this repository (local) |
| 1 | `01_download.sh` | Downloads and checks (md5) the two Mirauta .h5 files |
| 1b | `02_h5_structure.py` | Optional: prints the structure of an .h5 file |
| 2 | `03_h5_scan.sbatch` + `03_h5_scan.py` | Inspection only: structure, fields, p-value histogram, cis window, coverage of the 33 genes and 29 variants (no association results extracted); writes `tables/h5_scan_candidate_genes.tsv` (symbol to Ensembl IDs) |
| 3 | `04_download_external.sbatch` | eQTL Catalogue r8 HipSci "ge" parquet, liftOver chain, 1000 Genomes sample panel |
| 4 | `05_sign_check.sbatch` + `05_sign_check.py` | Allele of the Mirauta beta: strong associations (p < 1e-8) are lifted over GRCh37 to GRCh38 and compared in sign with the eQTL Catalogue (ALT allele), assuming beta = second allele of `snp_id`; pQTL against Mirauta eQTL. Stops with a message if agreement is not > 90 % in one direction |
| 5 | `06_extract_1kg.sbatch` | +-500 kb 1000 Genomes EUR windows per lead variant (`ld/<rsid>.vcf.gz`) |
| 6 | `07_match_snps_genes.sbatch` + `07_match_snps_genes.py` | Match lead variant x candidate gene x feature: exact variant (direct) or best proxy (r2 >= 0.8, 1000 Genomes EUR, among the variants tested for that gene), beta oriented to the risk allele, palindromic variants flagged, Benjamini-Hochberg FDR separately for eQTL and pQTL; writes `tables/match_eqtl.tsv`, `match_pqtl.tsv` |
| 7 | `08_make_excel.py` | Supplementary Excel table (sheets eQTL, pQTL, README) from `match_*.tsv` and `sign_check_summary.tsv` (local) |
| 8 | `09_gene_lead_qtl_vs_prs_snp.sbatch` + `09_gene_lead_qtl_vs_prs_snp.py` | Context: strongest cis variant stored in the file for each tested gene/protein and its LD with the PMOS lead variant |

## Software

bcftools 1.25 (`envs/environment_rnaseq.yml`, environment `rnaseq`, which also provides NumPy, pandas and SciPy at the pinned versions) plus Python packages that are not in that environment: `h5py`, `duckdb` (2.0.1 was used), `pyliftover`, `statsmodels` (not used by the shipped scripts but present in the original environment) and `openpyxl`. Install them with `pip install --target "$HIPSCI_PYLIB" h5py duckdb==2.0.1 pyliftover openpyxl` and export `HIPSCI_PYLIB` (the sbatch scripts add it to `PYTHONPATH`), or install them in the active environment. The versions of `pyliftover`, `h5py` and `openpyxl` used for the shipped tables were not recorded.

## Notes and caveats

- The beta allele is not documented by the authors of the HipSci files. It was verified empirically (step 4: 98.4 % sign agreement on 160,589 strong gene-variant pairs; 99.7 % between pQTL and eQTL). The eQTL Catalogue dataset contains the same HipSci lines, so this validates the allele coding but is not an independent replication.
- The `beta_se` field of the Mirauta files is not consistent with their p-values; no standard error is reported (use P and FDR).
- Variants are matched by position and alleles (`snp_id` is `chr_pos_A1_A2`, GRCh37, without rsID). P-values are nominal; the HipSci files give all variants of the cis window (gene body +-250 kb, MAF > 5 %).
- "Not tested" or "SNP not available" is not evidence of absence of an effect: the pairs lack data (gene not quantified in iPSCs, low-MAF lead variant removed by the HipSci MAF filter) or power (202 lines; 44-202 for proteins).
- The scripts were run on the cluster in the order above and the tables in `results/` are their outputs. The text of the status and notes columns was written in another language in the first run; it was translated to English without any change to the numbers, and `07_match_snps_genes.py` now writes the English text directly (this edit was checked for syntax, not re-run on the cluster). `08_make_excel.py` was re-run locally on the translated tables to produce the Excel file.
