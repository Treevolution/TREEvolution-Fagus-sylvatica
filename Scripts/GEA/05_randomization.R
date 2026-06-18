# LFMM2 plot-level randomization - growing season

suppressPackageStartupMessages({
  library(LEA)
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(ragg)
})

# Settings
date_tag <- format(Sys.Date(), "%y%m%d")
dataset <- "seedlings" # or "trees"
K <- 2
n_random <- 3
set.seed(20250812)

# Files
iid_path <- sprintf("data/lfmm/251020_%s.iids.txt", dataset) # Sample order for LFMM matrix
# iid file created in slurm with: cut -f1 251020_seedlings.fam > 251020_seedlings.iids.txt
meta_csv <- sprintf("data/250711_metadata_filtered_%s.csv", dataset)
bim_file <- sprintf("data/plink/251020_%s.DR2_08.bim", dataset)
env_csv  <- "data/2023_growing_season_means_chosen_vars_no_outliers.csv"
rds_file <- file.path("rds_objects/lfmm", sprintf("gen4_%s_latest.rds", dataset))

# Output
out_dir <- file.path("plots", "gea_randomization", paste0("growing_", dataset))

# Environmental variables
vars_g <- c(
  "precipitation_radolan",
  "precipitation_radolan_rain_days",
  "rH_200",
  "rH_200_min",
  "SM_10",
  "Ta_10_max",
  "Ta_200_cool_days",
  "Ta_200",
  "Ta_200_max"
)

# Load genotypes
gen4 <- as.matrix(readRDS(rds_file))
storage.mode(gen4) <- "integer"

ids <- trimws(readLines(iid_path))
rownames(gen4) <- ids

# Load SNP info
bims <- fread(bim_file, col.names = c("CHR", "SNP", "CM", "BP", "A1", "A2"))
colnames(gen4) <- paste(bims$CHR, bims$BP, sep = ":")
SNP_ID <- paste0("chr", bims$CHR, "_", bims$BP)

# Load metadata
metadata <- fread(meta_csv)
setkey(metadata, new_sample_number)
metadata <- metadata[.(ids)]

# Load environment
grow <- fread(env_csv)

for (nm in setdiff(names(grow), "EP_Plot_ID")) {
  grow[[nm]] <- as.numeric(grow[[nm]])
}

# Run LFMM randomizations
for (var in vars_g) {
  
  # Match samples to environment
  dt <- merge(
    metadata[, .(new_sample_number, EP_Plot_ID)],
    grow[, .(EP_Plot_ID, value = get(var))],
    by = "EP_Plot_ID",
    all.x = TRUE,
    sort = FALSE
  )
  
  dt <- dt[match(ids, dt$new_sample_number)]
  mask <- !is.na(dt$value)
  
  Y <- gen4[mask, , drop = FALSE]
  dt_use <- dt[mask, ]
  ids_use <- ids[mask]
  
  for (r in 1:n_random) {
    
    # Permute plot-level values
    plot_env <- unique(dt_use[, .(EP_Plot_ID, value)])
    plot_env$value <- sample(plot_env$value)
    
    # Add randomized values
    dt_rand <- merge(
      dt_use[, .(new_sample_number, EP_Plot_ID)],
      plot_env,
      by = "EP_Plot_ID",
      all.x = TRUE,
      sort = FALSE
    )
    
    dt_rand <- dt_rand[match(ids_use, dt_rand$new_sample_number)]
    v <- as.numeric(scale(dt_rand$value))
    
    # Run LFMM
    mod <- lfmm2(input = Y, env = v, K = K)
    
    pv <- lfmm2.test(
      object = mod,
      input = Y,
      env = v,
      genomic.control = TRUE,
      linear = TRUE
    )
    
    # Save results
    res <- data.table(
      SNP = SNP_ID,
      pvalue = pv$pvalues,
      covariate = var,
      season = "growing"
    )
    
    fwrite(
      res,
      file.path(out_dir, sprintf(
        "%s_growing_%s_rand_run%d_%s_K%d.csv",
        date_tag, dataset, r, var, K
      ))
    )
  }
}

# Plot randomized LFMM results
# Plot settings
p_clamp <- 1e-300
main_chr <- as.character(1:12)

# SNP positions for plotting
loci_info <- data.frame(
  SNP_ID = SNP_ID,
  CHROM = as.character(bims$CHR),
  POS = bims$BP
)

loci_info_plot <- loci_info %>%
  filter(CHROM %in% main_chr) %>%
  mutate(CHROM = factor(CHROM, levels = main_chr)) %>%
  arrange(CHROM, POS)

chr_lengths <- loci_info_plot %>%
  group_by(CHROM) %>%
  summarise(chr_len = max(POS), .groups = "drop")

chr_offsets <- c(0, cumsum(chr_lengths$chr_len)[-nrow(chr_lengths)])
names(chr_offsets) <- levels(loci_info_plot$CHROM)

loci_info_plot <- loci_info_plot %>%
  mutate(BPcum = POS + chr_offsets[as.character(CHROM)])

chr_midpoints <- loci_info_plot %>%
  group_by(CHROM) %>%
  summarise(center = (min(BPcum) + max(BPcum)) / 2, .groups = "drop")

# Bonferroni line
bonf_line <- -log10(0.05 / nrow(loci_info))

# Plot each variable
for (var in vars_g) {
  
  # Load randomized runs
  rand_files <- file.path(
    out_dir,
    sprintf("%s_growing_%s_rand_run%d_%s_K%d.csv",
            date_tag, dataset, 1:n_random, var, K)
  )
  
  rand_all <- rbindlist(lapply(seq_along(rand_files), function(i) {
    dt <- fread(rand_files[i])
    setnames(dt, "SNP", "SNP_ID")
    dt[, run := paste0("random", i)]
    dt[, pvalue := pmax(as.numeric(pvalue), p_clamp)]
    dt[, mlp := -log10(pvalue)]
    dt
  }))
  
  # Add SNP positions
  manh <- merge(rand_all, loci_info_plot, by = "SNP_ID", all.x = TRUE)
  manh <- manh[!is.na(BPcum)]
  
  # Manhattan plot
  p <- ggplot(manh, aes(BPcum, mlp, color = CHROM)) +
    geom_point(alpha = 0.6, size = 0.5) +
    geom_hline(yintercept = bonf_line, linetype = "dashed") +
    scale_x_continuous(
      breaks = chr_midpoints$center,
      labels = chr_midpoints$CHROM
    ) +
    scale_color_manual(
      values = rep(c("grey70", "grey40"), length.out = length(main_chr))
    ) +
    facet_wrap(~ run, ncol = 1, scales = "free_y") +
    labs(
      x = "Chromosome",
      y = expression(-log[10](p)),
      title = sprintf("Randomized LFMM runs | %s | %s", dataset, var)
    ) +
    theme_classic() +
    theme(
      legend.position = "none",
      axis.text.x = element_text(hjust = 0.5)
    )
  
  # Save plot
  ggsave(
    file.path(
      out_dir,
      sprintf("%s_growing_%s_Manhattan_random_runs_%s_K%d.png",
              date_tag, dataset, var, K)
    ),
    p,
    width = 11,
    height = 9,
    dpi = 300,
    device = ragg::agg_png
  )
}

