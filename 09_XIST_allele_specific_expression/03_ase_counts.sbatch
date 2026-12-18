#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Release file: 09_XIST_allele_specific_expression/03_ase_counts.sbatch
# Produces: allele-specific read counts at the heterozygous exonic SNPs of each line (X non-PAR, and autosomes as positive control) from the existing STAR alignments.
# Run: sbatch --array=1-<n lines> 09_XIST_allele_specific_expression/03_ase_counts.sbatch   (after 01_x_het_sites.sbatch; source config/config.sh; mkdir -p logs)
# Extra variable (config/config.sh): RNA_SAMPLES_TSV = tab-separated table with a header; column 1 = FASTQ/BAM folder name, column 2 = iPSC line (e.g. HELxxx.y); other columns are not read.
# Counting rules: uniquely mapped reads only (STAR MAPQ 255), base quality >= 20, no BAQ, indels ignored; duplicates are not marked (no UMIs). Depth filters are applied in 04_ase_analysis.py.
# ---------------------------------------------------------------------------
#SBATCH --job-name=ase_count
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_PARTITION
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=logs/%x_%A_%a.out
: "${PROJECT_DIR:?Set PROJECT_DIR and CODE_DIR first: source config/config.sh}"; : "${RNA_SAMPLES_TSV:?}"
set -eo pipefail
P="${PROJECT_DIR}/PRS"; A="$P/XIST_ASE"; W="$A/work"; C="$W/counts"; mkdir -p "$C"
eval "${CONDA_SETUP:-true}"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate rnaseq
FA="$P/reference/star_gencode_v50/GRCh38.primary_assembly.genome.fa"
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$W/sites/lines.txt")
FQ=$(awk -F'\t' -v l="$LINE" 'NR>1 && $2==l {print $1}' "$RNA_SAMPLES_TSV")
BAM="$P/rnaseq/star/$FQ/$FQ.bam"
[ -n "$LINE" ] && [ -s "$BAM" ] && [ -s "${BAM}.bai" ] || { echo "ERROR: line/BAM not found ($LINE)"; exit 1; }
echo "line $LINE: counting"
for TAG in X A; do
  bcftools mpileup -f "$FA" -R "$W/sites/$LINE.$TAG.regions" -q 255 -Q 20 -B -I -d 1000000 -a FORMAT/AD,FORMAT/DP -Ou "$BAM" \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%AD]\t[%DP]\n' > "$C/$LINE.$TAG.counts.tsv"
  echo "  $TAG: $(wc -l < "$W/sites/$LINE.$TAG.regions") sites requested, $(wc -l < "$C/$LINE.$TAG.counts.tsv") with reads"
done
echo done
