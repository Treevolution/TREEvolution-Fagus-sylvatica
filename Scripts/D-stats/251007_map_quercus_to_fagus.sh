#!/usr/bin/env bash
set -euo pipefail

# inputs
REF_FAGUS="Bhaga_reference.fasta"
REF_OAK="Qro_reference.fasta"
VCF_FAGUS="fagus_input.vcf.gz"
THREADS="${THREADS:-$(nproc)}"

# index inputs
samtools faidx "$REF_FAGUS"
tabix -p vcf "$VCF_FAGUS" 2>/dev/null || true

# normalize ingroup
bcftools norm -f "$REF_FAGUS" -Oz -o Fagus.filtered.norm.vcf.gz "$VCF_FAGUS"
tabix -p vcf Fagus.filtered.norm.vcf.gz

# map outgroup
minimap2 -x asm20 -a -t "$THREADS" "$REF_FAGUS" "$REF_OAK" \
| samtools sort -@ "$THREADS" -o QroAsm_on_Fagus.bam
samtools index QroAsm_on_Fagus.bam

# call outgroup SNPs
bcftools mpileup -f "$REF_FAGUS" -T Fagus.filtered.norm.vcf.gz -q 0 -Q 0 -Ou QroAsm_on_Fagus.bam \
| bcftools call -m -Ov -o QroAsm_at_FagusSnps.vcf

# keep biallelic SNPs
bcftools norm -f "$REF_FAGUS" -Ov -o QroAsm.norm.vcf QroAsm_at_FagusSnps.vcf
bcftools view -m2 -M2 -v snps -Ov QroAsm.norm.vcf > QroAsm.biallelic.vcf
bgzip -f QroAsm.biallelic.vcf
tabix -p vcf QroAsm.biallelic.vcf.gz

# merge samples
bcftools merge -m none -Oz \
  -o Fagus_plus_QroAsm.shared.vcf.gz \
  Fagus.filtered.norm.vcf.gz QroAsm.biallelic.vcf.gz
tabix -p vcf Fagus_plus_QroAsm.shared.vcf.gz

# rename to Qro
bcftools query -l Fagus_plus_QroAsm.shared.vcf.gz | sort > merged.samples
bcftools query -l Fagus.filtered.norm.vcf.gz | sort > fagus.samples
comm -13 fagus.samples merged.samples > new.samples || true

NEWSAMPLE=$(head -n1 new.samples 2>/dev/null || true)
if [[ -n "${NEWSAMPLE}" ]]; then
  printf "%s\tQro\n" "$NEWSAMPLE" > sample_rename.txt
  bcftools reheader -s sample_rename.txt -Oz \
    -o Fagus_plus_QroAsm.renamed.vcf.gz \
    Fagus_plus_QroAsm.shared.vcf.gz
  tabix -p vcf Fagus_plus_QroAsm.renamed.vcf.gz
else
  cp Fagus_plus_QroAsm.shared.vcf.gz Fagus_plus_QroAsm.renamed.vcf.gz
  cp Fagus_plus_QroAsm.shared.vcf.gz.tbi Fagus_plus_QroAsm.renamed.vcf.gz.tbi
fi

# rename contigs
bcftools view -h Fagus_plus_QroAsm.renamed.vcf.gz \
| grep -oP '(?<=ID=)chromosome:[^,>]+' \
| grep -E '^chromosome:[0-9]+$' \
| awk -F: '{print $0"\t"$2}' > chr_rename.map

bcftools annotate --rename-chrs chr_rename.map -Oz \
  -o Fagus_plus_QroAsm.numeric.vcf.gz \
  Fagus_plus_QroAsm.renamed.vcf.gz
tabix -p vcf Fagus_plus_QroAsm.numeric.vcf.gz

REGS=$(awk '{print $2}' chr_rename.map | sort -n | uniq | paste -sd, -)

bcftools view -r "$REGS" -Oz \
  -o Fagus_plus_QroAsm.primary.numeric.vcf.gz \
  Fagus_plus_QroAsm.numeric.vcf.gz
tabix -p vcf Fagus_plus_QroAsm.primary.numeric.vcf.gz

# VCF to PLINK
plink --vcf Fagus_plus_QroAsm.primary.numeric.vcf.gz \
      --double-id \
      --make-bed \
      --out dstat_clean

# fix SNP IDs
awk 'BEGIN{OFS="\t"}{id=$2; if(id=="."||id=="") id=$1":"$4":"$5":"$6; $2=id; print}' \
  dstat_clean.bim > dstat_clean.bim.tmp
mv dstat_clean.bim.tmp dstat_clean.bim

# set phenotype
awk 'BEGIN{OFS=" "}{$6=1; print}' dstat_clean.fam > dstat_clean.fam.tmp
mv dstat_clean.fam.tmp dstat_clean.fam

# convertf parameter file
cat > par.PED.EIGENSTRAT <<EOF
genotypename:    dstat_clean.bed
snpname:         dstat_clean.bim
indivname:       dstat_clean.fam
outputformat:    EIGENSTRAT
genotypeoutname: dstat_qroasm.geno
snpoutname:      dstat_qroasm.snp
indivoutname:    dstat_qroasm.ind
familynames:     YES
EOF

# run convertf
convertf -p par.PED.EIGENSTRAT