#!/usr/bin/env bash
#SBATCH --job-name=vcf2lfmm
#SBATCH --partition=compute
#SBATCH --cpus-per-task=4
#SBATCH --mem=40G
#SBATCH --time=04:00:00
#SBATCH --output=logs/vcf2lfmm_%j.out
#SBATCH --error=logs/vcf2lfmm_%j.err

set -euo pipefail

module purge
module load devel/miniforge/24.9.2
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /home/fr/fr_fr/fr_ml1168/.conda/envs/r-lfmm

VCFS=(
  "data/DR2_filtered_data/2025_10_20_seedlings.DR2_08.vcf.gz"
  "data/DR2_filtered_data/2025_10_20_trees.DR2_08.vcf.gz"
)

for VCF in "${VCFS[@]}"; do
  [[ -f "$VCF" ]] || continue

  base="$(basename "$VCF" .vcf.gz)"
  stem="data/lfmm/${base}"
  gds="data/gds/${base}.gds"

  echo "Processing: $VCF"

  Rscript - <<RS
suppressPackageStartupMessages({
  library(SNPRelate)
  library(LEA)
})

vcf_file <- "${VCF}"
stem <- "${stem}"
gds_file <- "${gds}"

# vcf to gds
snpgdsVCF2GDS(
  vcf.fn = vcf_file,
  out.fn = gds_file,
  method = "copy.num.of.ref",
  snpfirstdim = TRUE,
  ignore.chr.prefix = "chr",
  verbose = TRUE
)

# gds to ped
g <- snpgdsOpen(gds_file, readonly = TRUE)
snpgdsGDS2PED(g, stem)
snpgdsClose(g)

# ped to lfmm
ped_file <- paste0(stem, ".ped")
lfmm_file <- paste0(stem, ".lfmm")

ped2lfmm(ped_file, lfmm_file, force = FALSE)
RS

done

echo "Done."