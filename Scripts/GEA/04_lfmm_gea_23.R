# LFMM2 GEA - growing season

# Packages
suppressPackageStartupMessages({
  library(LEA)
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(ragg)
})

# Settings
date_tag <- format(Sys.Date(), "%y%m%d")
dataset <- "seedlings"   # "seedlings" or "trees"
K <- 2
fdr.output <- 0.05

# Input
lfmm_file <- sprintf("data/lfmm/251020_%s.DR2_08.lfmm", dataset)
iid_path  <- sprintf("data/lfmm/251020_%s.iids.txt", dataset)
meta_csv  <- sprintf("data/250711_metadata_filtered_%s.csv", dataset)
bim_file  <- sprintf("data/plink/251020_%s.DR2_08.bim", dataset)
env_csv   <- "data/2023_growing_season_means_chosen_vars_no_outliers.csv"

# Output
plots_dir <- sprintf("plots/%s_growing", dataset)
res_dir   <- sprintf("results/%s_growing", dataset)
rds_dir   <- "rds_objects/lfmm"

# Genotypes
rds_file <- file.path(rds_dir, sprintf("gen4_%s_latest.rds", dataset)) 

if (file.exists(rds_file)) {
  gen4 <- readRDS(rds_file)
} else {
  gen4 <- as.matrix(read.lfmm(lfmm_file))
  storage.mode(gen4) <- "integer"
  saveRDS(gen4, rds_file)
}

# IDs
ids <- trimws(readLines(iid_path))
rownames(gen4) <- ids

# SNP info
bims <- fread(bim_file, col.names = c("CHR", "SNP", "CM", "BP", "A1", "A2"))
colnames(gen4) <- paste(bims$CHR, bims$BP, sep = ":")

# Metadata
metadata <- fread(meta_csv)
setkey(metadata, new_sample_number)
metadata <- metadata[.(ids)]

# Environment
grow <- fread(env_csv)

num_cols <- names(grow)[sapply(grow, function(x) {
  is.numeric(x) || suppressWarnings(!any(is.na(as.numeric(x))))
})]

for (nm in setdiff(num_cols, "EP_Plot_ID")) {
  grow[[nm]] <- as.numeric(grow[[nm]])
}

vars_g <- setdiff(num_cols, "EP_Plot_ID")

# Manhattan coords
main_chr <- as.character(1:12)
is_main <- as.character(bims$CHR) %in% main_chr

chr_lengths <- tapply(bims$BP[is_main], as.character(bims$CHR)[is_main], max)[main_chr]
chr_offsets <- c(0, cumsum(chr_lengths)[-length(chr_lengths)])
names(chr_offsets) <- main_chr

BPcum_all <- rep(NA_real_, nrow(bims))
BPcum_all[is_main] <- bims$BP[is_main] + chr_offsets[as.character(bims$CHR[is_main])]

chr_mid <- data.frame(
  CHROM = main_chr,
  center = sapply(main_chr, function(ch) {
    mean(BPcum_all[is_main & as.character(bims$CHR) == ch], na.rm = TRUE)
  })
)

# Manhattan plot
plot_manhattan <- function(pvals, qvals, outfile, title) {
  ok <- !is.na(BPcum_all) & is.finite(pvals)
  
  df <- data.frame(
    BPcum = BPcum_all[ok],
    CHROM = factor(as.character(bims$CHR[ok]), levels = main_chr),
    p = pvals[ok],
    q = qvals[ok]
  )
  
  bonf <- -log10(0.05 / sum(is.finite(pvals)))
  fdr_cut <- suppressWarnings(max(pvals[qvals <= fdr.output], na.rm = TRUE))
  fdr_line <- if (is.finite(fdr_cut)) -log10(fdr_cut) else NA
  
  cols <- rep(c("grey70", "grey40"), length.out = length(main_chr))
  names(cols) <- main_chr
  
  p <- ggplot(df, aes(BPcum, -log10(p), color = CHROM)) +
    geom_point(size = 0.5, alpha = 0.6) +
    geom_point(data = df[df$q <= fdr.output, ], color = "red", size = 0.6) +
    geom_hline(yintercept = bonf, linetype = "dashed", color = "blue") +
    { if (is.finite(fdr_line)) geom_hline(yintercept = fdr_line, linetype = "dotted", color = "red") } +
    scale_x_continuous(breaks = chr_mid$center, labels = chr_mid$CHROM) +
    scale_color_manual(values = cols) +
    labs(x = "Chromosome", y = expression(-Log[10](p)), title = title) +
    theme_classic() +
    theme(
      legend.position = "none",
      axis.text.x = element_text(hjust = 0.5)
    ) +
    coord_cartesian(ylim = c(0, 15))
  
  ggsave(outfile, p, width = 10, height = 6, dpi = 300, device = ragg::agg_png)
}

# LFMM
reslist <- list()

gif_sig <- data.frame(
  covariate = vars_g,
  gif = NA_real_,
  n_signif = NA_integer_
)

for (i in seq_along(vars_g)) {
  
  # Variable
  var <- vars_g[i]
  
  # Match env
  dt <- merge(
    metadata[, .(new_sample_number, EP_Plot_ID)],
    grow[, .(EP_Plot_ID, value = get(var))],
    by = "EP_Plot_ID",
    all.x = TRUE,
    sort = FALSE
  )
  
  # Filter data
  mask <- !is.na(dt$value)
  Y <- gen4[mask, , drop = FALSE]
  v <- as.numeric(scale(dt$value[mask]))
  
  # Fit model
  mod <- lfmm2(input = Y, env = v, K = K)
  
  # Test SNPs
  pv <- lfmm2.test(
    object = mod,
    input = Y,
    env = v,
    genomic.control = TRUE,
    linear = TRUE
  )
  
  # Results
  res <- data.frame(
    SNP = paste0("chr", bims$CHR, "_", bims$BP),
    zscore = pv$zscores,
    pvalue = pv$pvalues,
    qvalue = p.adjust(pv$pvalues, "fdr"),
    covariate = var,
    season = "growing"
  )
  
  reslist[[var]] <- res
  gif_sig$gif[i] <- pv$gif
  gif_sig$n_signif[i] <- sum(res$qvalue <= fdr.output)
  
  # Save tables
  fwrite(
    res,
    file.path(res_dir, sprintf("%s_growing_Allresults_%s_%s_K%d.csv", date_tag, dataset, var, K))
  )
  
  fwrite(
    res %>% filter(qvalue <= fdr.output),
    file.path(res_dir, sprintf("%s_growing_Outliers_%s_%s_K%d.csv", date_tag, dataset, var, K))
  )
  
  # Save plot
  plot_manhattan(
    res$pvalue,
    res$qvalue,
    file.path(plots_dir, sprintf("%s_growing_Manhattan_%s_%s_K%d.png", date_tag, dataset, var, K)),
    sprintf("Manhattan %s | %s", dataset, var)
  )
}

# Combine
all_res <- rbindlist(reslist)

# Save summaries
fwrite(
  gif_sig,
  file.path(res_dir, sprintf("%s_growing_%s_gif_sig_K%d.csv", date_tag, dataset, K))
)

fwrite(
  all_res,
  file.path(res_dir, sprintf("%s_growing_%s_lfmm_all_values_K%d.csv", date_tag, dataset, K))
)