#!/usr/bin/env bash
#SBATCH --job-name=smartpca
#SBATCH --partition=compute
#SBATCH --time=2-00:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=80G
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

module purge
module load bio/plink/1.9
export PATH="/src/EIG/bin:$PATH"

DATE_TAG=$(date +%y%m%d)

# Make sample-to-population map from .keep files
rm -f popmap.tsv
for f in data/*.keep; do
  pop=$(basename "$f" .keep)
  awk -v P="$pop" 'BEGIN{OFS="\t"}{gsub(/\r/,""); iid=(NF>=2?$2:$1); if(iid!="") print iid,P}' "$f" >> popmap.tsv
done
sort -k1,1 -u popmap.tsv > popmap.tmp && mv popmap.tmp popmap.tsv

# Use population as FID for EIGENSTRAT labels
awk 'NR==FNR{pop[$1]=$2; next} {iid=$2; if(iid in pop) print $1,$2,pop[iid],iid}' \
  popmap.tsv data/250711_filtered_maf005_all.DR2_08.fam > "${DATE_TAG}_update_ids.txt"

# Create POP-coded PLINK dataset
plink \
  --bfile data/250711_filtered_maf005_all.DR2_08 \
  --update-ids "${DATE_TAG}_update_ids.txt" \
  --set-missing-var-ids @:# \
  --make-bed \
  --out "${DATE_TAG}_pca.pop"

# Convert PLINK to EIGENSTRAT
cat > "${DATE_TAG}_par.BED2EIGENSTRAT" <<EOF
genotypename:       ${DATE_TAG}_pca.pop.bed
snpname:            ${DATE_TAG}_pca.pop.bim
indivname:          ${DATE_TAG}_pca.pop.fam
outputformat:       EIGENSTRAT
genotypeoutname:    ${DATE_TAG}_pca.eigenstrat.geno
snpoutname:         ${DATE_TAG}_pca.eigenstrat.snp
indivoutname:       ${DATE_TAG}_pca.eigenstrat.ind
familynames:        YES
EOF

convertf -p "${DATE_TAG}_par.BED2EIGENSTRAT" > "${DATE_TAG}_convertf.log"

# Run PCA and export 10 PCs
cat > "${DATE_TAG}_pca_10PCs.par" <<EOF
genotypename:   ${DATE_TAG}_pca.eigenstrat.geno
snpname:        ${DATE_TAG}_pca.eigenstrat.snp
indivname:      ${DATE_TAG}_pca.eigenstrat.ind
evecoutname:    ${DATE_TAG}_pca_10PCs.evec
evaloutname:    ${DATE_TAG}_pca_10PCs.eval
altnormstyle:   NO
numoutevec:     10
numoutlieriter: 0
outliersigmathresh: 6
qtmode:         0
EOF

smartpca -p "${DATE_TAG}_pca_10PCs.par" > "${DATE_TAG}_pca_10PCs.log"

# Calculate explained variance per PC
awk '
  {eig[NR]=$1; sum+=$1}
  END{
    cum=0
    for(i=1;i<=NR;i++){
      p=eig[i]/sum
      cum+=p
      printf("PC\t%d\teigenvalue\t%.10f\tprop\t%.10f\tcumprop\t%.10f\n", i, eig[i], p, cum)
    }
  }
' "${DATE_TAG}_pca_10PCs.eval" > "${DATE_TAG}_pca_10PCs.variance.tsv"