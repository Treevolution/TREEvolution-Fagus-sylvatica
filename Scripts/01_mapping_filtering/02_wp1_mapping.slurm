#!/bin/bash
#SBATCH --job-name=mapping_wp1
#SBATCH --output=logs/mapping_wp1_%j.out
#SBATCH --error=logs/mapping_wp1_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=10-00:00:00
#SBATCH --mem=120G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=mail

# This script aligns F. sylvatica WGS data to the chromosome-level assembly "Bagha" reference genome (Mishra et al. 2021)

set -euo pipefail

# print JobID
echo "$SLURM_JOB_ID"

# Load necessary modules
module load bio/samtools/1.21
module load bio/picardtools/3.4.0
module load bio/cutadapt/5.2
module load bio/bwa/0.7.19

# paths
BASE_DIR="/data/wp1_fastq"
ref="/data/ref/GCA_907173295.1_Bhaga_Chr_genomic_unique.fasta"

cd "$BASE_DIR"

# threads per sample
bwa_threads=6
sort_threads=2

# sample ID file
samples="BeechTREEvol_WGS_wp1_IDs.txt"

# output status files
mapped_list="mapped_samples_wp1.txt"
missing_list="missing_samples_wp1.txt"
failed_list="failed_samples_wp1.txt"

# map and sort in parallel
cat "$samples" | parallel --will-cite -j 8 '
  set -euo pipefail

  i={}

  mkdir -p "$i"

  r1="${i}/${i}.R1.fastq.gz"
  r2="${i}/${i}.R2.fastq.gz"

  bam="${i}/${i}_sorted.bam"
  tmpbam="${i}/${i}_sorted.tmp.bam"
  err="${i}/${i}_mem_sort.err"
  sorttmp="${i}/${i}_sorttmp"

  if [[ -s "$bam" ]]; then
    echo "Skipping $i: sorted BAM already exists"
    exit 0
  fi

  rm -f "$tmpbam"
  rm -rf "$sorttmp"

  rgentry="@RG\tID:${i}\tPL:DNBSEQ\tPU:${i}\tSM:${i}"

  {
    bwa mem -R "$rgentry" -M -v 3 -t '"$bwa_threads"' '"$ref"' "$r1" "$r2" \
      | samtools sort -@ '"$sort_threads"' -m 2G -T "$sorttmp" -o "$tmpbam" -

    samtools quickcheck "$tmpbam"

    mv "$tmpbam" "$bam"
    rm -rf "$sorttmp"
  } 2> "$err"
'

# create list of successfully mapped samples
> "$mapped_list"
> "$missing_list"

while read i; do
  bam="${i}/${i}_sorted.bam"

  if [[ -s "$bam" ]]; then
    echo "$i" >> "$mapped_list"
  else
    echo "$i" >> "$missing_list"
  fi
done < "$samples"

# create list of samples with non-empty error logs
> "$failed_list"

while read i; do
  err="${i}/${i}_mem_sort.err"

  if [[ -s "$err" ]]; then
    echo "$i" >> "$failed_list"
  fi
done < "$samples"

echo "mapping and sorting wp1 done"
echo "Mapped samples:  $(wc -l < "$mapped_list")"
echo "Missing samples: $(wc -l < "$missing_list")"
echo "Samples with non-empty error logs: $(wc -l < "$failed_list")"

# submit next job
sbatch --dependency=afterok:$SLURM_JOB_ID /jobs/03_wp1_stats_calc.slurm
