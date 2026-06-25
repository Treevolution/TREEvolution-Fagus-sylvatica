#!/usr/bin/env bash
#SBATCH --job-name=001_ld_tree_seedling_binning_for_decay
#SBATCH --partition=compute
#SBATCH --time=48:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=400G
#SBATCH --output=logs/ld_tree_seedling_binning_001_for_decay_%j.out
#SBATCH --error=logs/ld_tree_seedling_binning_001_for_decay_%j.err

set -euo pipefail

# config
DATE_TAG="$(date +%y%m%d)"
OUTDIR="data/ld_decay_binned"
mkdir -p "${OUTDIR}"

# bin size
BINS=(5)

# decompression
DECOMP="zcat"
command -v pigz >/dev/null 2>&1 && DECOMP="pigz -dc"

# inputs
groups=("SEEDLING" "TREE")
ld_files=(
  "data/ld_calc_per_tree_seedling/260203_filtered_maf005_all.DR2_08_SEEDLING_ld_r2_0_w500kb.ld.gz"
  "data/ld_calc_per_tree_seedling/260203_filtered_maf005_all.DR2_08_TREE_ld_r2_0_w500kb.ld.gz"
)

# group (= SEEDLING / TREE) loop
for i in "${!groups[@]}"; do
  grp="${groups[$i]}"
  LD_GZ="${ld_files[$i]}"

  # binning loop
  for BIN in "${BINS[@]}"; do

    # output path
    OUT="${OUTDIR}/${DATE_TAG}_${grp}_ld_decay_w500kb_bin${BIN}bp.tsv"

    # bin LD pairs
    ${DECOMP} "${LD_GZ}" | \
    awk -v BIN="${BIN}" 'BEGIN{OFS="\t"}
      NR==1{
        for(i=1;i<=NF;i++){
          if($i=="CHR_A") cCHRA=i
          if($i=="BP_A")  cBPA=i
          if($i=="BP_B")  cBPB=i
          if($i=="R2")    cR2=i
        }
        print "chr","dist_bin_bp","mean_r2","n_pairs"
        next
      }
      {
        chr = $cCHRA
        gsub(/^ +| +$/, "", chr)
        d = $cBPB - $cBPA
        if(d < 0) d = -d
        b = int(d / BIN) * BIN
        key = chr SUBSEP b
        sum[key] += $cR2
        n[key]   += 1
      }
      END{
        for(key in n){
          split(key, a, SUBSEP)
          chr=a[1]; b=a[2]
          print chr, b, sum[key]/n[key], n[key]
        }
      }' | sort -k1,1n -k2,2n > "${OUT}"

  done
done