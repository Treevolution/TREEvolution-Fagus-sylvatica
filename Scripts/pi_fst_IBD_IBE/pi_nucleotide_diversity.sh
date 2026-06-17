#!/usr/bin/env bash
#SBATCH --job-name=pi_calc
#SBATCH --partition=compute
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=120G
#SBATCH --output=logs/251014_pi_calc_%j.log
#SBATCH --error=logs/251014_pi_calc_%j.err
module purge
module load compiler/gnu/14.2
module load bio/bcftools/1.21
module load bio/vcftools/0.1.17

# --- paths ---
DIR="/genomics_analysis/data"
VCF="${DIR}/DR2_filtered_data/250711_filtered_maf005_all.DR2_08.vcf.gz" #no LD-pruning vcf, only monomorphic   
POPDIR="${DIR}"   # prov_ALB.txt, prov_HAI.txt, prov_SCH.txt live here
OUTDIR="${DIR}/pi_results/$(date +%Y_%m_%d)"

# --- subset by population (ALB / HAI / SCH) ---
bcftools view -S "${POPDIR}/prov_ALB.txt" -O z -o "${OUTDIR}/ALB.vcf.gz" "$VCF"
bcftools view -S "${POPDIR}/prov_HAI.txt" -O z -o "${OUTDIR}/HAI.vcf.gz" "$VCF"
bcftools view -S "${POPDIR}/prov_SCH.txt" -O z -o "${OUTDIR}/SCH.vcf.gz" "$VCF"

# index
bcftools index "${OUTDIR}/ALB.vcf.gz"
bcftools index "${OUTDIR}/HAI.vcf.gz"
bcftools index "${OUTDIR}/SCH.vcf.gz"

# --- windowed nucleotide diversity (π) per pop, 10 kb non-overlapping windows ---
vcftools --gzvcf "${OUTDIR}/ALB.vcf.gz" --window-pi 10000 --window-pi-step 10000 --out "${OUTDIR}/pi_ALB"
vcftools --gzvcf "${OUTDIR}/HAI.vcf.gz" --window-pi 10000 --window-pi-step 10000 --out "${OUTDIR}/pi_HAI"
vcftools --gzvcf "${OUTDIR}/SCH.vcf.gz" --window-pi 10000 --window-pi-step 10000 --out "${OUTDIR}/pi_SCH"