#!/bin/bash
#SBATCH --job-name=prepare_wp1
#SBATCH --output=logs/prepare_wp1_%j.out
#SBATCH --error=logs/prepare_wp1_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=40:00:00
#SBATCH --mem=40G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=mail

# This script merges sequencing lanes for each WP1 sample and creates FASTQ file lists and read count summaries.

set -euo pipefail

echo "$SLURM_JOB_ID"

# load modules
module load system/parallel/20250122

# paths
BASE_DIR="/xxx/"
FASTQ_DIR="${BASE_DIR}/data/wp1_fastq"

cd "$FASTQ_DIR"

# create sample ID list from folder names
find . -mindepth 1 -maxdepth 1 -type d -exec basename {} \; | sort \
  > BeechTREEvol_WGS_wp1_IDs.txt

# merge R1 and R2 files inside each sample folder
cat BeechTREEvol_WGS_wp1_IDs.txt | parallel -j "$SLURM_CPUS_PER_TASK" --will-cite '
  i={}

  r1_out="${i}/${i}.R1.fastq.gz"
  r2_out="${i}/${i}.R2.fastq.gz"

  # skip if merged files already exist
  if [[ -s "$r1_out" && -s "$r2_out" ]]; then
    echo "Skipping $i: merged R1/R2 exist"
    exit 0
  fi

  # merge all R1 files inside sample folder
  find "$i" -maxdepth 1 -type f -name "*_1.fq.gz" | sort | xargs cat > "$r1_out"

  # merge all R2 files inside sample folder
  find "$i" -maxdepth 1 -type f -name "*_2.fq.gz" | sort | xargs cat > "$r2_out"
'

# create list of merged FASTQ files
find . -mindepth 2 -maxdepth 2 -type f -name "*.R[12].fastq.gz" | sort \
  > BeechTREEvol_WGS_wp1_list.txt

# count reads per merged FASTQ file
cat BeechTREEvol_WGS_wp1_list.txt | \
  parallel -j "$SLURM_CPUS_PER_TASK" --will-cite 'zcat {} | awk "END{print NR/4}" > {}.len'

# make table with read counts
{
  echo -e "fastq_file\treads"

  find . -mindepth 2 -maxdepth 2 -type f -name "*.fastq.gz.len" | sort | while read i; do
    fastq=${i%.len}
    echo -e -n "$fastq\t"
    cat "$i"
  done

} > BeechTREEvol_WGS_wp1_length.tsv

echo "FASTQ merge, lists and read counts wp1 done"


# submit next job
sbatch --dependency=afterok:$SLURM_JOB_ID jobs/02_wp1_mapping.slurm
