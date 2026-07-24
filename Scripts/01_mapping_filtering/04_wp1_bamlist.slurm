#!/bin/bash
#SBATCH --job-name=bamlist_wp1
#SBATCH --output=/logs/bamlist_wp1_%j.out
#SBATCH --error=/logs/bamlist_wp1_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=7-0
#SBATCH --mem=120G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=mail

# This script creates a list of all sorted BAM files, indexes any missing BAM indices, and submits the SNP calling job after successful completion.

# create bam list
set -euo pipefail

echo "$SLURM_JOB_ID"

module load bio/samtools/1.21

BASE_DIR="/data/wp1_fastq"
cd "$BASE_DIR"

# make file with list of all sorted BAMs
find . -type f -name "*_sorted.bam" | sort > BAMLIST_wp1

# index BAMs in parallel
cat BAMLIST_wp1 | parallel --will-cite -j "$SLURM_CPUS_PER_TASK" '
  if [[ ! -s {}.bai ]]; then
    samtools index {}
  fi
'

# count BAMs
echo "Number of BAMs:"
wc -l BAMLIST_wp1

echo "BAM list and indexing wp1 done"

# submit SNP calling job only if this job finished successfully
sbatch --dependency=afterok:$SLURM_JOB_ID \
  /jobs/05_wp1_SNP_calling.slurm
