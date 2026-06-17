#!/bin/bash
#SBATCH --job-name=calc_fst_plot_lifestage
#SBATCH --partition=compute
#SBATCH --output=logs/calc_fst_plot_lifestage_%j.out
#SBATCH --error=logs/calc_fst_plot_lifestage_%j.err
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G

set -euo pipefail

module purge
module load bio/vcftools/0.1.17

BASE="/pfs/10/work/fr_ml1168-fagus"
DATA="${BASE}/data"
POPDIR="${DATA}/fst"
VCF="${DATA}/250711_filtered_maf005_all.DR2_08.bim.indep.vcf"
OUTDIR="${BASE}/plots/fst"

mkdir -p "${OUTDIR}"

WIN=10000
STEP=10000
MIN_N=4

# classes to process
CLASSES=("surv_seed" "dead_seed") # change classes to eg trees, seedlings

shopt -s nullglob

for class in "${CLASSES[@]}"; do

  echo "[INFO] Processing class: ${class}"

  # collect only files of this class with enough samples
  declare -a popfiles=()
  for f in "${POPDIR}"/prov_*_"${class}".txt; do
    n=$(wc -l < "$f" | tr -d ' ')
    (( n >= MIN_N )) && popfiles+=("$f")
  done

  if (( ${#popfiles[@]} < 2 )); then
    echo "[WARN] Fewer than 2 population files for ${class}, skipping"
    continue
  fi

  processed=()

  for f1 in "${popfiles[@]}"; do
    p1=$(basename "$f1" .txt)   # e.g. prov_AEW04_trees

    for f2 in "${popfiles[@]}"; do
      [[ "$f1" == "$f2" ]] && continue

      p2=$(basename "$f2" .txt) # e.g. prov_AEW05_trees

      key=$(printf "%s\n%s\n" "$p1" "$p2" | sort | tr '\n' '_')
      [[ " ${processed[*]} " == *" ${key} "* ]] && continue

      name1="${p1#prov_}"   # AEW04_trees
      name2="${p2#prov_}"   # AEW05_trees

      out="${OUTDIR}/${name1}_vs_${name2}"
      fst_file="${out}.windowed.weir.fst"

      # skip finished files
      if [[ -s "$fst_file" ]] && [[ $(wc -l < "$fst_file") -ge 2 ]]; then
        echo "[SKIP] $(basename "$fst_file") exists"
        processed+=("$key")
        continue
      fi

      echo "[RUN] ${name1} vs ${name2}"

      vcftools \
        --vcf "${VCF}" \
        --weir-fst-pop "${f1}" \
        --weir-fst-pop "${f2}" \
        --fst-window-size "${WIN}" \
        --fst-window-step "${STEP}" \
        --out "${out}"

      processed+=("$key")
    done
  done
done

echo "[DONE] FST results in: ${OUTDIR}"
