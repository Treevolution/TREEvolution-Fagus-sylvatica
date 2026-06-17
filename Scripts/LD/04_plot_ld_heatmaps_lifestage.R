#!/usr/bin/env Rscript
# Extract LD around outlier SNPs from allele frequency comparisons
# save LD heatmaps per genomic region and life stage (seedlings, trees). 
# Outliers are clustered into regions if their ±50 kb windows overlap 
# For each region, LD pairs are extracted from PLINK LD files within a ±1 Mb 
# window and plotted as heatmaps with the outlier block highlighted.

# config
date_tag <- "251126"
out_dir <- "plots"
cache_base_dir <- "data/ld_regions"
outlier_window_bp <- 50000L   # cluster SNPs if ±50 kb windows overlap
plot_window_bp <- 1000000L    # plot LD in ±1 Mb region

# inputs
groups <- data.table::data.table(
  group_tag = c("SEEDLING", "TREE"),
  ld_file = c(
    "data/ld_calc_per_tree_seedling/251205_filtered_maf005_all.DR2_08_SEEDLING_ld_r2_002.ld.gz",
    "data/ld_calc_per_tree_seedling/251205_filtered_maf005_all.DR2_08_TREE_ld_r2_002.ld.gz"
  )
)

# packages
library(data.table)
library(ggplot2)
library(ragg)

# dirs
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_base_dir, recursive = TRUE, showWarnings = FALSE)

# outlier SNP table from allele frequency comparison 
outliers <- data.table::fread(text = "
SNP\tCHROM\tPOS
10_2861442\t10\t2861442
10_16577607\t10\t16577607
10_16577618\t10\t16577618
10_16577621\t10\t16577621
10_16577630\t10\t16577630
10_16577642\t10\t16577642
10_16577648\t10\t16577648
10_16577661\t10\t16577661
10_16577663\t10\t16577663
10_16577681\t10\t16577681
10_16577690\t10\t16577690
10_16577699\t10\t16577699
12_23644005\t12\t23644005
12_23644007\t12\t23644007
12_23644013\t12\t23644013
12_23644016\t12\t23644016
12_23644019\t12\t23644019
12_23644034\t12\t23644034
5_29565256\t5\t29565256
5_29565262\t5\t29565262
7_1750320\t7\t1750320
7_1750323\t7\t1750323
7_1750326\t7\t1750326
7_1750329\t7\t1750329
7_1750341\t7\t1750341
", header = TRUE)

# define outlier regions
outliers[, CHROM := as.character(CHROM)]
setorder(outliers, CHROM, POS)
outliers[, region_id := cumsum(c(1L, diff(POS) > 2L * outlier_window_bp)), by = CHROM]

# region windows
regions <- outliers[, .(
  min_bp = min(POS),
  max_bp = max(POS)
), by = .(CHROM, region_id)]
regions[, center_bp := as.integer(round((min_bp + max_bp) / 2))]
regions[, start_bp := pmax(1L, center_bp - plot_window_bp)]
regions[, end_bp := center_bp + plot_window_bp]
setorder(regions, CHROM, region_id)

# LD colour palette
pal_ld <- colorRampPalette(c(
  "#FFFFE0","#FFFFB2","#FFFF66","#FFE34D","#FFC94D",
  "#FFA500","#FF7F24","#FF4500","#FF0000","#B20000"
))(11)

# cached LD extraction
get_ld_region <- function(ld_file, cache_dir, chr, start_bp, end_bp, date_tag, group_tag) {
  cache_file <- file.path(
    cache_dir,
    sprintf("%s_%s_chr%s_%d_%d_ld_region.rds", date_tag, group_tag, chr, start_bp, end_bp)
  )
  if (file.exists(cache_file)) return(readRDS(cache_file))
  cmd <- sprintf(
    "zcat %s | awk 'NR==1 || ($1==\"%s\" && $5==\"%s\" && $2>=%d && $2<=%d && $6>=%d && $6<=%d)'",
    shQuote(ld_file),
    chr, chr,
    start_bp, end_bp,
    start_bp, end_bp
  )
  ld_reg <- data.table::fread(cmd = cmd)
  if (nrow(ld_reg) == 0L) return(NULL)
  saveRDS(ld_reg, cache_file)
  ld_reg
}

# group (tree or seedling) loop
for (gi in seq_len(nrow(groups))) {
  
  # group config
  group_tag <- groups$group_tag[gi]
  ld_file <- groups$ld_file[gi]
  cache_dir <- file.path(cache_base_dir, group_tag)
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  
  # region loop
  for (ri in seq_len(nrow(regions))) {
    
    chr <- regions$CHROM[ri]
    rid <- regions$region_id[ri]
    start_bp <- regions$start_bp[ri]
    end_bp <- regions$end_bp[ri]
    
    # load LD region
    ld_reg <- get_ld_region(ld_file, cache_dir, chr, start_bp, end_bp, date_tag, group_tag)
    if (is.null(ld_reg)) next
    
    # outliers in region
    reg_out <- outliers[CHROM == chr & region_id == rid]
    
    # SNP order
    pos <- unique(rbind(
      unique(ld_reg[, .(SNP = SNP_A, BP = BP_A)]),
      unique(ld_reg[, .(SNP = SNP_B, BP = BP_B)])
    ))
    setorder(pos, BP)
    ld_reg[, SNP_A := factor(SNP_A, levels = pos$SNP)]
    ld_reg[, SNP_B := factor(SNP_B, levels = pos$SNP)]
    ld_reg[, idx_A := as.integer(SNP_A)]
    ld_reg[, idx_B := as.integer(SNP_B)]
    
    # outlier block indices
    out_pos <- pos[BP %in% reg_out$POS]
    if (nrow(out_pos) == 0L) {
      idx_min <- idx_max <- NA_integer_
    } else {
      idx <- match(out_pos$SNP, pos$SNP)
      idx_min <- min(idx)
      idx_max <- max(idx)
    }
    
    # region label
    region_label <- sprintf("chr%s_region%d_%d_%d", chr, rid, start_bp, end_bp)
    
    # heatmap plot
    p_hm <- ggplot(ld_reg, aes(x = SNP_A, y = SNP_B, fill = R2)) +
      geom_tile() +
      scale_fill_gradientn(colours = pal_ld, limits = c(0, 1), name = expression(LD ~ (r^2))) +
      labs(x = NULL, y = NULL, title = sprintf("[%s] LD heatmap %s", group_tag, region_label)) +
      theme(axis.text.x = element_blank(), axis.text.y = element_blank(), axis.ticks = element_blank())
    
    # highlight outlier block
    if (!is.na(idx_min) && !is.na(idx_max)) {
      rect_df <- data.frame(
        xmin = idx_min - 0.5,
        xmax = idx_max + 0.5,
        ymin = idx_min - 0.5,
        ymax = idx_max + 0.5
      )
      p_hm <- p_hm +
        geom_rect(
          data = rect_df,
          aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
          inherit.aes = FALSE,
          colour = "black",
          fill = NA,
          linewidth = 0.3
        )
    }
    
    # save PNG
    hm_file <- file.path(out_dir, sprintf("%s_%s_ld_heatmap_%s.png", date_tag, group_tag, region_label))
    ggsave(filename = hm_file, plot = p_hm, width = 6, height = 6, units = "in", dpi = 300, device = ragg::agg_png)
  }
}