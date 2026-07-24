#!/bin/bash
#SBATCH --job-name=concatVCF_wp1
#SBATCH --output=/logs/concatVCF_wp1_%j.out
#SBATCH --error=/logs/concatVCF_wp1_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=7-0
#SBATCH --mem=60G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=mail

# This script concatenates chromosome-specific VCF files into a single genome-wide VCF, indexes the final file, and submits the variant filtering job upon successful completion.

set -euo pipefail

echo "$SLURM_JOB_ID"

module load bio/bcftools/1.21

BASE_DIR="/data/wp1_fastq"
CHROMS="/data/ref/chrom_list.txt"

cd "$BASE_DIR"

test -s "$CHROMS"

# create VCF list in reference/chromosome order
rm -f wp1_vcf_list.txt

while read -r chr; do
  safe_chr=$(echo "$chr" | sed "s/:/_/g")
  vcf="bcftools_wgs_wp1/bcftools_wgs_wp1_${safe_chr}.vcf.gz"

  test -s "$vcf"
  echo "$vcf" >> wp1_vcf_list.txt
done < "$CHROMS"

# concatenate VCFs in chromosome order
bcftools concat \
  -f wp1_vcf_list.txt \
  -Oz \
  -o wp1_all_sorted.vcf.gz

# index final VCF
bcftools index -t wp1_all_sorted.vcf.gz

echo "VCF concat wp1 done"

# submit hard filtering job only if this job finished successfully
sbatch --dependency=afterok:$SLURM_JOB_ID \
  /jobs/07_wp1_hard_filtering.slurm
