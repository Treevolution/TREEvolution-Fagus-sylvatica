#!/bin/bash
#SBATCH --job-name=hardfilter_wp1
#SBATCH --output=/logs/hardfilter_wp1_%j.out
#SBATCH --error=/logs/hardfilter_wp1_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=7-0
#SBATCH --mem=60G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=mail

# This script masks low-quality genotypes, applies basic variant filters, removes unnecessary FORMAT fields, and submits the soft-filtering job.
# The goal is to reduce initial file size. 

set -euo pipefail

echo "$SLURM_JOB_ID"

module load bio/bcftools/1.21

THREADS="${SLURM_CPUS_PER_TASK:-8}"

BASE_DIR="/data/wp1_fastq"
VCF="${BASE_DIR}/wp1_all_sorted.vcf.gz"
OUTDIR="${BASE_DIR}/hard_filtering"

mkdir -p "$OUTDIR"
cd "$OUTDIR"

test -s "$VCF"

# Add INFO tags
bcftools +fill-tags "$VCF" \
  --threads "$THREADS" \
  -Oz \
  -o wp1_with_tags.vcf.gz \
  -- \
  -t AC,AN,MAF,NS,AC_Het,F_MISSING

# Filter heterozygosity
bcftools view \
  --threads "$THREADS" \
  -i '(INFO/AC_Het/INFO/NS)<=0.9' \
  -Oz \
  -o wp1_filtered_max_het.vcf.gz \
  wp1_with_tags.vcf.gz

# Mask genotypes
bcftools +setGT wp1_filtered_max_het.vcf.gz \
  --threads "$THREADS" \
  -Ou \
  -- \
  -t q \
  -n './.' \
  -i 'FMT/DP<3 | FMT/GQ<5' \
| bcftools view \
    --threads "$THREADS" \
    -Oz \
    -o wp1_genotypes_masked.vcf.gz

# Add updated tags
bcftools +fill-tags wp1_genotypes_masked.vcf.gz \
  --threads "$THREADS" \
  -Oz \
  -o wp1_masked_with_tags.vcf.gz \
  -- \
  -t AC,AN,MAF,NS,AC_Het,F_MISSING

# Filter variants
bcftools view \
  --threads "$THREADS" \
  -i 'QUAL>=40 && INFO/MAF>=0.01 && INFO/F_MISSING<=0.9' \
  -Oz \
  -o wp1_hardfiltered.vcf.gz \
  wp1_masked_with_tags.vcf.gz

# Remove FORMAT fields
bcftools annotate \
  --threads "$THREADS" \
  -x FORMAT/PL,FORMAT/DV \
  -Oz \
  -o wp1_hardfiltered_no_PL_DV.vcf.gz \
  wp1_hardfiltered.vcf.gz

# Index output
bcftools index \
  --threads "$THREADS" \
  -t \
  wp1_hardfiltered_no_PL_DV.vcf.gz

echo "Hard filtering done"

# Submit soft filtering
sbatch --dependency=afterok:$SLURM_JOB_ID \
  /jobs/08_wp1_soft_filtering.slurm