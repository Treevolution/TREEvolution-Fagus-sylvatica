# Annotate outlier SNPs from AF shifts with overlapping genes and 
# functional annotations from the Bhaga gff files provided by Mishra et al. 2022

#load libs
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
})

# Input files
res_files <- list.files("plots/allele_frequencies/annotations", "_OUTLIERS.tsv$", full.names = TRUE)
gff_file1 <- "data/Bhaga_genes.gff3"
gff_file2 <- "data/Bhaga_genes_annotated.gff"

# Read gene coordinates
gff1 <- fread(gff_file1, sep = "\t", header = FALSE, skip = "#")
setnames(gff1, 1:9, c("CHROM", "SOURCE", "FEATURE", "START", "END", "SCORE", "STRAND", "PHASE", "INFO"))

genes <- gff1 %>%
  filter(FEATURE == "gene") %>%
  transmute(
    CHROM = sub("^Bhaga_", "", CHROM),
    GENE_START = as.integer(START),
    GENE_END = as.integer(END),
    GENE_ID = sub(".*ID=([^;]+).*", "\\1", INFO)
  ) %>%
  as.data.table()

# Read functional annotation
gff2 <- fread(gff_file2, sep = "\t", header = FALSE, skip = "#")
setnames(gff2, 1:9, c("CHROM", "SOURCE", "FEATURE", "START", "END", "SCORE", "STRAND", "PHASE", "INFO"))

annot <- gff2 %>%
  filter(FEATURE %in% c("CDS", "mRNA")) %>%
  mutate(row_id = row_number()) %>%
  separate_rows(INFO, sep = ";") %>%
  separate(INFO, c("key", "value"), sep = "=", extra = "merge", fill = "right") %>%
  pivot_wider(row_id, names_from = key, values_from = value, values_fn = paste, values_sep = ";") %>%
  mutate(GENE_ID = sub("\\.t\\d+(\\.cds)?$", "", ID)) %>%
  distinct(GENE_ID, .keep_all = TRUE) %>%
  select(GENE_ID, Description, Gene, Ontology_term, Ontology_id, Enzyme_code, Enzyme_name) %>%
  as.data.table()

# Annotate outlier files
for (res_file in res_files) {
  
  res <- fread(res_file)
  
  snps <- res %>%
    transmute(
      SNP = ID,
      CHROM = as.character(CHROM),
      POS = as.integer(POS),
      SNP_START = POS,
      SNP_END = POS,
      mean_deltaAF = if ("mean_deltaAF" %in% names(res)) mean_deltaAF else NA_real_,
      p_t = if ("p_t" %in% names(res)) p_t else NA_real_,
      padj_bonf = if ("padj_bonf" %in% names(res)) padj_bonf else NA_real_,
      padj_fdr = if ("padj_fdr" %in% names(res)) padj_fdr else NA_real_,
      logp_t = if ("logp_t" %in% names(res)) logp_t else NA_real_,
      comparison = if ("comparison" %in% names(res)) comparison else NA_character_,
      Location = if ("Location" %in% names(res)) Location else NA_character_,
      survival = if ("survival" %in% names(res)) survival else NA_character_,
      n_pairs = if ("n_pairs" %in% names(res)) n_pairs else NA_integer_,
      n_eff = if ("n_eff" %in% names(res)) n_eff else NA_integer_
    ) %>%
    as.data.table()
  
  setkey(snps, CHROM, SNP_START, SNP_END)
  setkey(genes, CHROM, GENE_START, GENE_END)
  
  # Overlap SNPs with genes
  ov <- foverlaps(
    snps,
    genes,
    by.x = c("CHROM", "SNP_START", "SNP_END"),
    by.y = c("CHROM", "GENE_START", "GENE_END"),
    nomatch = 0L
  )
  
  if (nrow(ov) == 0) next
  
  # Add functional annotation
  out <- merge(ov, annot, by = "GENE_ID", all.x = TRUE)[
    , .(
      SNP, CHROM, POS,
      mean_deltaAF, p_t, padj_bonf, padj_fdr, logp_t,
      comparison, Location, survival, n_pairs, n_eff,
      GENE_ID, GENE_START, GENE_END,
      Description, Gene, Ontology_term, Ontology_id, Enzyme_code, Enzyme_name
    )
  ][order(CHROM, POS, GENE_START)]
  
  out_file <- file.path(
    "plots/allele_frequencies/annotations",
    paste0(sub("_OUTLIERS.tsv$", "", basename(res_file)), "_annotated.csv")
  )
  
  fwrite(out, out_file)
}