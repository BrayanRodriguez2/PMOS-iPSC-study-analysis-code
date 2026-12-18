#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Release file: 09_XIST_allele_specific_expression/01_x_het_sites.sbatch
# Produces: heterozygous exonic SNPs per donor (X non-PAR, and autosomes as positive control) from the RAW array genotypes (no imputation).
# Run: sbatch 09_XIST_allele_specific_expression/01_x_het_sites.sbatch   (after: source config/config.sh; mkdir -p logs)
# Paths and ID lists are variables from config/config.sh; individual-level data are NOT part of this repository.
# Extra variables (set in config/config.sh):
#   LINE_DONOR_MAP        tab-separated file, no header: <iPSC line, e.g. HELxxx.y> <array sample ID (IID of the PLINK .fam)>   (held by the data owners)
#   CONTAMINATED_SAMPLE_IDS   comma-separated array IDs whose array DNA is contaminated: these donors are NOT genotyped here (false heterozygous calls)
# ---------------------------------------------------------------------------
#SBATCH --job-name=ase_sites
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_PARTITION
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=logs/%x_%j.out
: "${PROJECT_DIR:?Set PROJECT_DIR and CODE_DIR first: source config/config.sh}"; : "${CODE_DIR:?}"; : "${LINE_DONOR_MAP:?}"
set -eo pipefail
P="${PROJECT_DIR}/PRS"; A="$P/XIST_ASE"; W="$A/work"; T="$A/results/tables"; mkdir -p "$W" "$T"
eval "${CONDA_SETUP:-true}"
CB="$(conda info --base)"; source "$CB/etc/profile.d/conda.sh"       # kept in a variable: 'conda info' is not callable once an environment is active
BF="$P/genotypes/plink_bin/b38"                    # raw array genotypes, GRCh38, 140 samples (read-only)
FA="$P/reference/star_gencode_v50/GRCh38.primary_assembly.genome.fa"; GTF="$P/reference/star_gencode_v50/gencode.v50.primary_assembly.annotation.gtf"

# donors used: all lines of the map except those with contaminated array DNA
awk -F'\t' -v bad=",${CONTAMINATED_SAMPLE_IDS:-}," 'index(bad, "," $2 ",")==0 {print $2 "\t" $1}' "$LINE_DONOR_MAP" > "$W/donor2line.txt"
awk 'NR==FNR {m[$1]=1; next} ($2 in m) {print $1, $2}' "$W/donor2line.txt" "${BF}.fam" > "$W/keep.txt"   # FID can differ from IID: match on IID
[ "$(wc -l < "$W/keep.txt")" -eq "$(wc -l < "$W/donor2line.txt")" ] || { echo "ERROR: donor IDs not all found in the .fam"; exit 1; }
echo "donors genotyped: $(wc -l < "$W/keep.txt") of $(wc -l < "$LINE_DONOR_MAP") (excluded for contaminated array DNA: $(( $(wc -l < "$LINE_DONOR_MAP") - $(wc -l < "$W/keep.txt") )))"

( # plink2 runs in the 'prs' environment inside a subshell, so that the 'rnaseq' environment can be activated afterwards without stacking or deactivating
  conda activate prs
  # variant QC on all 140 women (all samples are genetically female): SNPs, call rate >= 95 %, HWE p >= 1e-6
  plink2 --bfile "$BF" --chr 1-22,X --snps-only just-acgt --geno 0.05 --hwe 1e-6 --write-snplist --out "$W/pass_variants" | tail -n 4
  # raw genotypes of the donors at those variants
  plink2 --bfile "$BF" --keep "$W/keep.txt" --extract "$W/pass_variants.snplist" --export vcf bgz id-paste=iid --out "$W/donors_raw" | tail -n 3
)
conda activate rnaseq
bcftools reheader -s "$W/donor2line.txt" -o "$W/donors.vcf.gz" "$W/donors_raw.vcf.gz"; bcftools index -f "$W/donors.vcf.gz"
rm -f "$W/donors_raw.vcf.gz"                        # keeps the array IDs out of the work files
python "$CODE_DIR/09_XIST_allele_specific_expression/02_het_sites.py" --vcf "$W/donors.vcf.gz" --gtf "$GTF" --fasta "$FA" --sites-dir "$W/sites" --tables-dir "$T"
echo done
