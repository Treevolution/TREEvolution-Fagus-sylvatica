# LD pruning of filtered VCF file for downstream analysis

#!/usr/bin/env bash
#SBATCH --job-name=ld_prune
#SBATCH --partition=compute
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --output=logs/251014_ld_prune_%j.log
#SBATCH --error=logs/251014_ld_prune_%j.err

set -euo pipefail

# modules
module purge
module load bio/plink/1.9
module load bio/bcftools/1.21

# paths
DATA_DIR="/genomics_analysis/data"
IN_VCF="${DATA_DIR}/DR2_filtered_data/250711_filtered_maf005_all.DR2_08.vcf.gz"
OUT_PREFIX="${DATA_DIR}/250711_filtered_maf005_all.DR2_08"
mkdir -p logs

THREADS=24

# LD params
WIN_KB=50
STEP=5
R2=0.2

# temp stems
JOBTAG="${SLURM_JOB_ID:-$$}"
TMP_PREFIX="${DATA_DIR}/tmp_plink_${JOBTAG}"
TMP_PRUNE="${DATA_DIR}/tmp_pruned_${JOBTAG}"

# VCF to bed
plink \
  --vcf "$IN_VCF" \
  --double-id \
  --allow-extra-chr \
  --set-missing-var-ids @:#:\$1,\$2 \
  --threads $THREADS \
  --make-bed \
  --out "${TMP_PREFIX}"

# LD prune
plink \
  --bfile "${TMP_PREFIX}" \
  --allow-extra-chr \
  --threads $THREADS \
  --indep-pairwise ${WIN_KB}kb ${STEP} ${R2} \
  --out "${TMP_PRUNE}"

# write pruned VCF
plink \
  --bfile "${TMP_PREFIX}" \
  --allow-extra-chr \
  --threads $THREADS \
  --extract "${TMP_PRUNE}.prune.in" \
  --recode vcf-iid bgz \
  --out "${TMP_PRUNE}"

# final names
FINAL_VCF="${OUT_PREFIX}.bim.indep.vcf.gz"
FINAL_IN="${OUT_PREFIX}.bim.indep.prune.in"
FINAL_OUT="${OUT_PREFIX}.bim.indep.prune.out"

mv -f "${TMP_PRUNE}.vcf.gz" "$FINAL_VCF"
cp -f "${TMP_PRUNE}.prune.in" "$FINAL_IN"
cp -f "${TMP_PRUNE}.prune.out" "$FINAL_OUT"

# index VCF
bcftools index "$FINAL_VCF"