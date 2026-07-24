#!/bin/bash
#SBATCH --job-name=softfilter_wp1
#SBATCH --output=/logs/softfilter_wp1_%j.out
#SBATCH --error=/logs/softfilter_wp1_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=7-0
#SBATCH --mem=60G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=mail

# This script removes samples with high missingness, retains biallelic SNPs, recalculates INFO tags, and applies the final site filters.

set -euo pipefail

echo "$SLURM_JOB_ID"

module load bio/bcftools/1.21
module load bio/vcftools/0.1.17

THREADS="${SLURM_CPUS_PER_TASK:-8}"

BASE_DIR="/data/wp1_fastq"
INDIR="${BASE_DIR}/hard_filtering"
OUTDIR="${BASE_DIR}/soft_filtering"

VCF="${INDIR}/wp1_hardfiltered_no_PL_DV.vcf.gz"
MAX_SAMPLE_MISSING=0.6

mkdir -p "$OUTDIR"
cd "$OUTDIR"

test -s "$VCF"
test -s "${VCF}.tbi"

# Calculate missingness
vcftools \
  --gzvcf "$VCF" \
  --missing-indv \
  --out wp1_sample_missingness

# List samples
awk -v max_missing="$MAX_SAMPLE_MISSING" \
  'NR > 1 && $5 > max_missing {print $1}' \
  wp1_sample_missingness.imiss \
  > wp1_samples_remove.txt

# Remove samples
if [[ -s wp1_samples_remove.txt ]]; then
  bcftools view \
    --threads "$THREADS" \
    -S ^wp1_samples_remove.txt \
    -Oz \
    -o wp1_samples_filtered.vcf.gz \
    "$VCF"
else
  bcftools view \
    --threads "$THREADS" \
    -Oz \
    -o wp1_samples_filtered.vcf.gz \
    "$VCF"
fi

# Keep biallelic SNPs
bcftools view \
  --threads "$THREADS" \
  -m2 \
  -M2 \
  -v snps \
  -Oz \
  -o wp1_biallelic_snps.vcf.gz \
  wp1_samples_filtered.vcf.gz

# Recalculate tags
bcftools +fill-tags wp1_biallelic_snps.vcf.gz \
  --threads "$THREADS" \
  -Oz \
  -o wp1_recalculated_tags.vcf.gz \
  -- \
  -t AC,AN,MAF,F_MISSING,NS,AC_Het

# Filter sites
bcftools view \
  --threads "$THREADS" \
  -i 'QUAL>=40 && (INFO/DP/INFO/NS)<=40 && (INFO/AC_Het/INFO/NS)<=0.9 && INFO/F_MISSING<=0.2 && INFO/AC>=2 && (INFO/AN-INFO/AC)>=2' \
  -Oz \
  -o wp1_filtered.vcf.gz \
  wp1_recalculated_tags.vcf.gz

# Index output
bcftools index \
  --threads "$THREADS" \
  -t \
  wp1_filtered.vcf.gz

echo "Soft filtering done"

echo "Samples removed:"
wc -l wp1_samples_remove.txt

echo "Final variants:"
bcftools index -n wp1_filtered.vcf.gz