#!/bin/bash
#SBATCH --job-name=stats_wp2
#SBATCH --output=/logs/stats_wp2_%j.out
#SBATCH --error=/logs/stats_wp2_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --time=48:00:00
#SBATCH --mem=60G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=mail

# calculate basic mapping stats
# For an explanation of SAM flags see: https://broadinstitute.github.io/picard/explain-flags.html

# This script calculates mapping statistics for all BAM files to assess alignment quality before SNP calling.

set -euo pipefail

# print JobID
echo "Job ID: $SLURM_JOB_ID"

# load modules
module load bio/samtools/1.21

# set path
BASE_DIR="/data/wp1_fastq"

cd "$BASE_DIR"

# calculate basic mapping stats
{
  echo -e "bam\tall_reads\tmapped_reads\tmapq30_reads\tproperly_paired_reads"

  find . -type f -name "*_sorted.bam" | sort | while read -r i; do

    # run flagstat once
    flagstat=$(samtools flagstat "$i")

    # extract values
    all_reads=$(echo "$flagstat" | awk '/in total/ {print $1}')
    mapped_reads=$(echo "$flagstat" | awk '/ mapped / {print $1; exit}')
    properly_paired_reads=$(echo "$flagstat" | awk '/properly paired/ {print $1}')

    # count mapped reads with MAPQ >= 30
    mapq30_reads=$(samtools view -q 30 -c -F 260 "$i")

    # write output
    echo -e "${i}\t${all_reads}\t${mapped_reads}\t${mapq30_reads}\t${properly_paired_reads}"

  done

} > mapping_stats_wp1_30.tsv

echo "mapping stats wp1 done"

# submit merge job only if this job finished successfully
# sbatch --dependency=afterok:$SLURM_JOB_ID jobs/04_wp1_bamlist.slurm 
#inspect mapping stats, then run SNP calling
