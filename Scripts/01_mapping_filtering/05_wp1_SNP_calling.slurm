#!/bin/bash
#SBATCH --job-name=SNPcall_wp1
#SBATCH --output=/logs/SNPcall_wp1_%j.out
#SBATCH --error=/logs/SNPcall_wp1_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=30
#SBATCH --time=9-0
#SBATCH --mem=120G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=mail

# This script performs parallel SNP calling for all chromosomes from the indexed BAM files, creates compressed and indexed VCFs, and submits the VCF concatenation job.
set -euo pipefail

echo "$SLURM_JOB_ID"

module load bio/samtools/1.21
module load bio/bcftools/1.21

BASE_DIR="/data/wp1_fastq"
REF="/data/ref/GCA_907173295.1_Bhaga_Chr_genomic_unique.fasta"
CHROMS="/data/ref/chrom_list.txt"
BAMLIST="${BASE_DIR}/BAMLIST_wp1"

cd "$BASE_DIR"

test -s "$REF"
test -s "$CHROMS"
test -s "$BAMLIST"

mkdir -p bcftools_wgs_wp1

cat "$CHROMS" | parallel --will-cite --halt soon,fail=1 -j "$SLURM_CPUS_PER_TASK" '
  chr={}

  safe_chr=$(echo "$chr" | sed "s/:/_/g")

  bcftools mpileup -Ou \
    -q30 -Q20 \
    -a FORMAT/DP \
    -f '"$REF"' \
    -r "$chr" \
    -b '"$BAMLIST"' \
    2> bcftools_wgs_wp1/bcftools_wgs_wp1_${safe_chr}.err \
  | bcftools call -cv -f GQ -Oz \
      -o bcftools_wgs_wp1/bcftools_wgs_wp1_${safe_chr}.vcf.gz

  bcftools index -t \
      bcftools_wgs_wp1/bcftools_wgs_wp1_${safe_chr}.vcf.gz
'

echo "SNP calling wp1 done"

sbatch --dependency=afterok:$SLURM_JOB_ID \
  /jobs/06_wp1_concat_VCFs.slurm
