#!/usr/bin/env Rscript
# GO ORA and GSEA for LFMM results

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
  library(GO.db)
  library(AnnotationDbi)
})

# Settings
date_tag <- format(Sys.Date(), "%y%m%d")
season <- "growing"
flank_bp <- 5000L
minGSSize <- 5L
maxGSSize <- 5000L
plot_padj <- 0.05
plot_min_n <- 5L
show_n_max <- 20L

vars <- c(
  "precipitation_radolan",
  "precipitation_radolan_rain_days",
  "rH_200",
  "rH_200_max",
  "rH_200_min",
  "SM_10",
  "Ta_10",
  "Ta_10_max",
  "Ta_10_min",
  "Ta_200_cool_days",
  "Ta_200",
  "Ta_200_max",
  "Ta_200_min",
  "Ta_200_summer_days",
  "Ts_20",
  "Ts_50"
)

bg_files <- c(
  seedlings = "data/GO/260302_Bhaga_gene_background_seedling_lfmm_flank.tsv",
  trees     = "data/GO/260302_Bhaga_gene_background_tree_lfmm_flank.tsv"
)

for (dataset in names(bg_files)) {
  
  # Load background
  bg <- fread(bg_files[[dataset]])
  bg[, `:=`(
    gene_id = as.character(gene_id),
    chr = as.character(chr),
    start = as.integer(start),
    end = as.integer(end),
    Ontology_id = as.character(Ontology_id)
  )]
  
  bg <- bg[gene_id != "" & chr != "" & !is.na(start) & !is.na(end)]
  universe <- sort(unique(bg$gene_id))
  
  # Make gene ranges
  genes <- unique(bg[, .(gene_id, chr, start, end)])
  genes_gr <- GRanges(genes$chr, IRanges(genes$start, genes$end))
  mcols(genes_gr)$gene_id <- genes$gene_id
  
  start(genes_gr) <- pmax(1L, start(genes_gr) - flank_bp)
  end(genes_gr) <- end(genes_gr) + flank_bp
  
  # Make GO tables
  go_map <- bg[!is.na(Ontology_id) & Ontology_id != "", .(gene_id, Ontology_id)]
  go_map[, Ontology_id := gsub("\\s+", "", Ontology_id)]
  
  t2g <- go_map[, .(TERM = unlist(strsplit(Ontology_id, "[,;]+"))), by = gene_id]
  setnames(t2g, "gene_id", "GENE")
  t2g <- unique(t2g[grepl("^GO:\\d{7}$", TERM), .(TERM, GENE)])
  t2g <- t2g[GENE %in% universe]
  
  go_ids <- sort(unique(t2g$TERM))
  t2n <- data.frame(
    TERM = go_ids,
    NAME = AnnotationDbi::mapIds(GO.db, go_ids, "TERM", "GOID", multiVals = "first"),
    stringsAsFactors = FALSE
  )
  
  for (var in vars) {
    
    message(dataset, " | ", season, " | ", var)
    
    go_dir <- file.path("plots", "GO", dataset)
    
    out_file <- list.files(
      go_dir,
      pattern = sprintf("^\\d+(_\\d+)?_%s_Outliers_%s_%s_K2\\.csv$", season, dataset, var),
      full.names = TRUE
    )[1]
    
    gea_file <- list.files(
      go_dir,
      pattern = sprintf("^\\d+(_\\d+)?_%s_Allresults_%s_%s_K2\\.csv$", season, dataset, var),
      full.names = TRUE
    )[1]
    
    # when running GO analysis for the LFMM with env vars from 2021 for ALB, replace these csvs accordingly
    
    # ORA
    if (!is.na(out_file) && file.exists(out_file)) {
      
      out <- fread(out_file)
      out <- out[!grepl("^chrunknown", SNP)]
      out[, chr := sub("^chr", "Bhaga_", sub("_.*$", "", SNP))]
      out[, pos := as.integer(sub("^[^_]+_", "", SNP))]
      out <- out[!is.na(chr) & !is.na(pos)]
      
      snp_gr <- GRanges(out$chr, IRanges(out$pos, out$pos))
      hits <- findOverlaps(snp_gr, genes_gr, ignore.strand = TRUE)
      
      out_genes <- sort(unique(mcols(genes_gr)$gene_id[subjectHits(hits)]))
      out_genes <- out_genes[out_genes %in% universe]
      
      if (length(out_genes) > 0) {
        
        ego <- enricher(
          gene = out_genes,
          universe = universe,
          TERM2GENE = t2g,
          TERM2NAME = t2n,
          pAdjustMethod = "BH",
          pvalueCutoff = 1,
          qvalueCutoff = 1,
          minGSSize = minGSSize,
          maxGSSize = maxGSSize
        )
        
        ego_df <- as.data.table(as.data.frame(ego))
        
        if (nrow(ego_df) > 0) {
          
          outdir <- file.path(go_dir, season, "ORA")
          dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
          
          prefix <- paste(date_tag, dataset, season, var, "GO_ORA", sep = "_")
          fwrite(ego_df, file.path(outdir, paste0(prefix, "_results.tsv")), sep = "\t")
          
          ego_sig <- ego_df[p.adjust <= plot_padj & Count >= plot_min_n]
          
          if (nrow(ego_sig) > 0) {
            ego@result <- as.data.frame(ego_sig)
            
            p <- dotplot(
              ego,
              showCategory = min(show_n_max, nrow(ego_sig)),
              x = "GeneRatio",
              color = "p.adjust"
            ) +
              ggtitle(paste("GO ORA", dataset, season, var, sep = " | "))
            
            ggsave(file.path(outdir, paste0(prefix, "_dotplot_sig.png")), p, width = 10, height = 7, dpi = 300)
            ggsave(file.path(outdir, paste0(prefix, "_dotplot_sig.pdf")), p, width = 10, height = 7)
          }
        }
      }
    }
    
    # GSEA
    if (!is.na(gea_file) && file.exists(gea_file)) {
      
      gea <- fread(gea_file)
      gea <- gea[!grepl("^chrunknown", SNP)]
      gea[, chr := sub("^chr", "Bhaga_", sub("_.*$", "", SNP))]
      gea[, pos := as.integer(sub("^[^_]+_", "", SNP))]
      gea[, z := as.numeric(zscore)]
      gea <- gea[!is.na(chr) & !is.na(pos) & !is.na(z)]
      
      snp_gr <- GRanges(gea$chr, IRanges(gea$pos, gea$pos))
      hits <- findOverlaps(snp_gr, genes_gr, ignore.strand = TRUE)
      
      snp_gene <- unique(data.table(
        chr = gea$chr[queryHits(hits)],
        pos = gea$pos[queryHits(hits)],
        gene_id = mcols(genes_gr)$gene_id[subjectHits(hits)]
      ))
      
      setkey(gea, chr, pos)
      setkey(snp_gene, chr, pos)
      
      gene_scores <- merge(snp_gene, gea[, .(chr, pos, z)], by = c("chr", "pos"))
      gene_scores <- gene_scores[gene_id %in% universe, .(z_mean = mean(z)), by = gene_id]
      
      if (nrow(gene_scores) >= minGSSize) {
        
        gene_scores[, z_mean := z_mean + seq_len(.N) * 1e-12]
        gene_ranks <- gene_scores$z_mean
        names(gene_ranks) <- gene_scores$gene_id
        gene_ranks <- sort(gene_ranks, decreasing = TRUE)
        
        t2g_use <- t2g[GENE %in% names(gene_ranks)]
        t2n_use <- t2n[t2n$TERM %in% unique(t2g_use$TERM), , drop = FALSE]
        
        gsea <- GSEA(
          geneList = gene_ranks,
          TERM2GENE = t2g_use,
          TERM2NAME = t2n_use,
          minGSSize = minGSSize,
          maxGSSize = maxGSSize,
          pAdjustMethod = "BH",
          pvalueCutoff = 1,
          verbose = FALSE,
          by = "fgsea"
        )
        
        gsea_df <- as.data.table(as.data.frame(gsea))
        
        if (nrow(gsea_df) > 0) {
          
          outdir <- file.path(go_dir, season, "GSEA")
          dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
          
          prefix <- paste(date_tag, dataset, season, var, "GO_GSEA", sep = "_")
          fwrite(gsea_df, file.path(outdir, paste0(prefix, "_results.tsv")), sep = "\t")
          
          gsea_sig <- gsea_df[p.adjust <= plot_padj & setSize >= plot_min_n]
          
          if (nrow(gsea_sig) > 0) {
            gsea@result <- as.data.frame(gsea_sig)
            
            p <- dotplot(
              gsea,
              showCategory = min(show_n_max, nrow(gsea_sig)),
              split = ".sign"
            ) +
              facet_grid(. ~ .sign) +
              ggtitle(paste("GO GSEA", dataset, season, var, sep = " | "))
            
            ggsave(file.path(outdir, paste0(prefix, "_dotplot_sig.png")), p, width = 10, height = 7, dpi = 300)
            ggsave(file.path(outdir, paste0(prefix, "_dotplot_sig.pdf")), p, width = 10, height = 7)
          }
        }
      }
    }
  }
}