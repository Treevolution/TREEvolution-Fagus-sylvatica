#!/usr/bin/env bash
#SBATCH --job-name=fst_calc
#SBATCH --partition=compute
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=120G
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

# modules
module purge
module load bio/vcftools/0.1.17

# inputs
VCF="data/250711_filtered_maf005_all.DR2_08.bim.indep.vcf.gz"
P1="data/prov_ALB.txt"
P2="data/prov_HAI.txt"
P3="data/prov_SCH.txt"

# params
WIN=10000
STEP=10000

# ALB vs HAI
vcftools --gzvcf "$VCF" --weir-fst-pop "$P1" --weir-fst-pop "$P2" \
  --fst-window-size "$WIN" --fst-window-step "$STEP" --out data/ALB_vs_HAI

# ALB vs SCH
vcftools --gzvcf "$VCF" --weir-fst-pop "$P1" --weir-fst-pop "$P3" \
  --fst-window-size "$WIN" --fst-window-step "$STEP" --out data/ALB_vs_SCH

# HAI vs SCH
vcftools --gzvcf "$VCF" --weir-fst-pop "$P2" --weir-fst-pop "$P3" \
  --fst-window-size "$WIN" --fst-window-step "$STEP" --out data/HAI_vs_SCH