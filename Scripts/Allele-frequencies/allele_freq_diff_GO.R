#!/usr/bin/env Rscript

# GO ORA for paired deltaAF outlier tables

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(IRanges)
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
  library(GO.db)
  library(AnnotationDbi)
})

theme_set(theme_classic())

# Settings
gene_tsv  <- "data/GO/260115_Bhaga_gene_annotation_merged.tsv"
annot_dir <- "plots/allele_frequencies/annotations"
go_root   <- file.path(annot_dir, "GO")

# flank based on ld-decay 
flank_bp  <- 5000
minGSSize <- 4
maxGSSize <- 5000
padj_cut  <- 0.05
min_count <- 5

# save plot function
save_plot <- function(p, x, w = 10, h = 7) {
  ggsave(paste0(x, ".pdf"), p, width = w, height = h)
  ggsave(paste0(x, ".png"), p, width = w, height = h, dpi = 300)
}

# Extract variable name from filename
get_var <- function(x) {
  sub("_FULL\\.tsv$", "", sub("^\\d+_paired_ttest_DeltaAF_", "", basename(x)))
}

# Read SNP table and format columns
read_snp <- function(x) {
  fread(x)[, `:=`(
    chr = paste0("Bhaga_", CHROM),
    pos = as.integer(POS),
    p_t = pmax(pmin(as.numeric(p_t), 1 - 1e-300), 1e-300),
    mean_deltaAF = as.numeric(mean_deltaAF)
  )][!is.na(chr) & !is.na(pos)]
}

# Map SNPs to overlapping genes
map_snps <- function(x) {
  x <- x[chr %in% as.character(seqlevels(genes_gr))]
  snp_gr <- GRanges(x$chr, IRanges(x$pos, x$pos))
  hits <- findOverlaps(snp_gr, genes_gr)
  
  unique(data.table(
    chr = x$chr[queryHits(hits)],
    pos = x$pos[queryHits(hits)],
    gene_id = mcols(genes_gr)$gene_id[subjectHits(hits)]
  ))
}

# Read gene annotation
gene <- fread(gene_tsv)[gene_id != "" & chr != "" & !is.na(start) & !is.na(end)]

gene[, `:=`(
  gene_id = as.character(gene_id),
  chr = as.character(chr),
  start = as.integer(start),
  end = as.integer(end),
  Ontology_id = as.character(Ontology_id)
)]

# Build gene ranges
gene_iv <- unique(gene[, .(gene_id, chr, start, end)])

genes_gr <- GRanges(
  gene_iv$chr,
  IRanges(pmax(1L, gene_iv$start - flank_bp), gene_iv$end + flank_bp)
)

mcols(genes_gr)$gene_id <- gene_iv$gene_id

# Build GO mapping
t2g <- gene[
  !is.na(Ontology_id) & Ontology_id != "",
  .(TERM = unlist(strsplit(gsub("\\s+", "", Ontology_id), "[,;]+"))),
  by = .(GENE = gene_id)
]

t2g <- unique(t2g[grepl("^GO:\\d{7}$", TERM), .(TERM, GENE)])

go_ids <- sort(unique(t2g$TERM))

t2n <- data.table(
  TERM = go_ids,
  NAME = mapIds(GO.db, go_ids, "TERM", "GOID", multiVals = "first")
)

t2n[is.na(NAME) | NAME == "", NAME := TERM]

# Find input files
full_files <- list.files(annot_dir, "_FULL\\.tsv$", full.names = TRUE)
full_files <- full_files[!grepl("/GO/", full_files)]

for (bg_file in full_files) {
  
  # Setup
  out_file <- sub("_FULL\\.tsv$", "_OUTLIERS.tsv", bg_file)
  variable <- get_var(bg_file)
  outdir <- file.path(go_root, paste0("GO_", variable))
  prefix <- paste("paired_ttest_deltaAF", variable, "Bhaga_GO", sep = "_")
  
  # Read and map background SNPs
  bg <- read_snp(bg_file)
  map_all <- map_snps(bg)
  universe <- sort(unique(map_all$gene_id))
  
  # Prepare GO tables
  t2g_use <- t2g[GENE %in% universe]
  t2n_use <- t2n[TERM %in% unique(t2g_use$TERM)]
  
  # Save background mapping
  fwrite(
    map_all,
    file.path(outdir, paste0(prefix, "_background_SNP_gene.tsv")),
    sep = "\t"
  )
  
  if (!file.exists(out_file)) next
  
  # Read and map outlier SNPs
  out <- read_snp(out_file)
  map_out <- map_snps(out)
  out_genes <- sort(unique(map_out$gene_id))
  
  # Save outlier mapping
  fwrite(
    map_out,
    file.path(outdir, paste0(prefix, "_outlier_SNP_gene.tsv")),
    sep = "\t"
  )
  
  if (length(out_genes) == 0) next
  
  # Run ORA
  ego <- enricher(
    gene = out_genes,
    universe = universe,
    TERM2GENE = t2g_use,
    TERM2NAME = t2n_use,
    pAdjustMethod = "BH",
    pvalueCutoff = 1,
    qvalueCutoff = 1,
    minGSSize = minGSSize,
    maxGSSize = maxGSSize
  )
  
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) next
  
  # Save ORA results
  ego_df <- as.data.table(as.data.frame(ego))
  
  fwrite(
    ego_df,
    file.path(outdir, paste0(prefix, "_ORA_results.tsv")),
    sep = "\t"
  )
  
  # Plot significant ORA terms
  ego_sig <- ego_df[p.adjust <= padj_cut & Count >= min_count]
  if (nrow(ego_sig) == 0) next
  
  ego@result <- ego_sig
  
  save_plot(
    dotplot(ego, showCategory = min(20, nrow(ego_sig)), x = "GeneRatio", color = "p.adjust"),
    file.path(outdir, paste0(prefix, "_ORA_dotplot_sig"))
  )
  
  save_plot(
    barplot(ego, showCategory = min(20, nrow(ego_sig)), x = "GeneRatio", color = "p.adjust"),
    file.path(outdir, paste0(prefix, "_ORA_barplot_sig"))
  )
  
  # Export SNPs in significant GO terms
  sig_genes <- unique(t2g_use[TERM %in% ego_sig$ID, GENE])
  snps_go <- merge(map_out[gene_id %in% sig_genes], out, by = c("chr", "pos"), all.x = TRUE)
  
  fwrite(
    snps_go,
    file.path(outdir, paste0(prefix, "_ORA_sigTerms_outlierSNPs.tsv")),
    sep = "\t"
  )
}