#!/usr/bin/env bash
#SBATCH --job-name=HoHe_vcftools
#SBATCH --partition=compute
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

# modules
module purge
module load bio/vcftools/0.1.17
module load devel/miniforge/24.9.2
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /conda_envs/r-geomap
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 GOTO_NUM_THREADS=1

# inputs
VCF="data/DR2_filtered_data/250711_filtered_maf005_all.DR2_08.vcf.gz"
META="data/250711_metadata_filtered_all.csv"
DATE=$(date +%y%m%d)

# run het
vcftools --gzvcf "$VCF" --het --out "${DATE}_vcftools_het"

# summarize Ho/He
Rscript - <<RS
suppressPackageStartupMessages({library(readr); library(dplyr)})

# read vcftools heterozygosity output
het <- read_tsv("${DATE}_vcftools_het.het", show_col_types = FALSE)

# read metadata (contains Location and tree_seedling)
meta <- read_csv("$META", show_col_types = FALSE)

# merge vcftools results with metadata
dat <- het %>%
  rename(new_sample_number = INDV,   # sample ID column
         O_HOM = \`O(HOM)\`,          # observed homozygous sites
         E_HOM = \`E(HOM)\`) %>%      # expected homozygous sites
  inner_join(meta, by = "new_sample_number") %>%
  mutate(
    Ho = 1 - O_HOM / N_SITES,         # observed heterozygosity
    He = 1 - E_HOM / N_SITES          # expected heterozygosity
  )

# summarize heterozygosity by Location and life stage (tree vs seedling)
summ <- dat %>%
  group_by(Location, tree_seedling) %>%
  summarise(
    Ho_mean = mean(Ho, na.rm = TRUE),
    He_mean = mean(He, na.rm = TRUE),
    n = n(),                         # number of individuals
    .groups = "drop"
  )

# save result
write_csv(summ, paste0("${DATE}_HoHe_by_Location_LifeStage.csv"))

RS