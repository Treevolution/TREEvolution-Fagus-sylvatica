#!/bin/bash
#SBATCH --job-name=ld_tree_seedling
#SBATCH --partition=compute
#SBATCH --time=48:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=400G
#SBATCH --output=logs/ld_tree_seedling_%j.out
#SBATCH --error=logs/ld_tree_seedling_%j.err

set -euo pipefail

# config
DATE_TAG="260203"
VCF="data/250711_filtered_maf005_all.DR2_08.vcf.gz"

# PLINK files
BFILE_DIR="data"
BFILE_PREFIX="${BFILE_DIR}/${DATE_TAG}_filtered_maf005_all.DR2_08"

# LD output
LD_OUTDIR="data/ld_calc_per_tree_seedling"

# sample lists
KEEP_TREE="data/TREE.keep"
KEEP_SEEDLING="data/SEEDLING.keep"

# LD parameters
LD_WINDOW_KB=500
LD_WINDOW_SNP=99999
LD_WINDOW_R2=0

# threads
THREADS="${SLURM_CPUS_PER_TASK:-8}"

# modules
module purge
module load bio/plink/1.9 || module load plink/1.9 || true

# convert VCF to PLINK
if [[ ! -f "${BFILE_PREFIX}.bed" ]]; then
  plink \
    --vcf "${VCF}" \
    --allow-extra-chr \
    --double-id \
    --set-missing-var-ids @:#:\$1:\$2 \
    --make-bed \
    --threads "${THREADS}" \
    --out "${BFILE_PREFIX}"
fi

# group (= TREE / SEEDLING) loop
for grp in TREE SEEDLING; do

  if [[ "${grp}" == "TREE" ]]; then
    KEEP_FILE="${KEEP_TREE}"
  else
    KEEP_FILE="${KEEP_SEEDLING}"
  fi

  LD_PREFIX="${LD_OUTDIR}/${DATE_TAG}_filtered_maf005_all.DR2_08_${grp}_ld_r2_0_w${LD_WINDOW_KB}kb"

  plink \
    --bfile "${BFILE_PREFIX}" \
    --allow-extra-chr \
    --keep "${KEEP_FILE}" \
    --chr 1-12 \
    --r2 gz with-freqs \
    --ld-window "${LD_WINDOW_SNP}" \
    --ld-window-kb "${LD_WINDOW_KB}" \
    --ld-window-r2 "${LD_WINDOW_R2}" \
    --threads "${THREADS}" \
    --out "${LD_PREFIX}"

done