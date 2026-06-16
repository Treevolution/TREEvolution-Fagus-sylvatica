#################### admixture_run_snmf_and_plot_K2toK6.R ####################
# Purpose:
# Convert VCF to LEA format, run SNMF for K = 1–20, save cross-entropy results,
# and create admixture barplots for the best runs from K = 2–6.

suppressPackageStartupMessages({
  library(LEA)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

# Decompress VCF
system("gunzip -k data/250711_filtered_maf005_all.DR2_08.bim.indep.vcf.gz")

# Convert VCF to .geno
vcf2geno(
  "data/250711_filtered_maf005_all.DR2_08.bim.indep.vcf",
  output.file = "data/filtered_maf005_all.DR2_08.bim.indep.geno"
)

geno_file <- "data/filtered_maf005_all.DR2_08.bim.indep.geno"

# Run SNMF
project <- snmf(
  geno_file,
  K = 1:20,
  entropy = TRUE,
  repetitions = 10,
  CPU = 1,
  project = "new"
)

# Save project
saveRDS(project, "rds_objects/admixture/snmf_project_object.rds")

# Extract cross-entropy
Ks <- sort(unique(project@K))

entropy_df <- data.frame(
  K = Ks,
  CrossEntropy = vapply(Ks, function(k) min(cross.entropy(project, K = k)), numeric(1))
)

# Save cross-entropy table
write.table(
  entropy_df,
  "plots/admixture/snmf_cross_entropy.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Plot cross-entropy
p_entropy <- ggplot(entropy_df, aes(K, CrossEntropy)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  theme_minimal()

ggsave("plots/admixture/snmf_cross_entropy.pdf", p_entropy, width = 8, height = 5)

# Load metadata
meta <- read.csv("data/250711_metadata_filtered_all.csv", stringsAsFactors = FALSE)

plot_col   <- "EP_Plot_ID"
loc_col    <- "Location"
sample_col <- "sample_ID_renamed"

# Set population order
meta[[loc_col]] <- factor(meta[[loc_col]], levels = c("ALB", "HAI", "SCH"))

# Kelly colors for ancestry clusters
kelly6 <- c(
  "#803E75", # purple
  "#FFB300", # yellow
  "#C10020", # red
  "#00538A", # blue
  "#A6BDD7", # light blue
  "#7F180D"  # brown
)

for (best_k in 2:6) {
  
  # Best run for K
  best_run <- which.min(cross.entropy(project, K = best_k))
  
  # Extract Q matrix
  qmatrix <- as.data.frame(Q(project, K = best_k, run = best_run))
  colnames(qmatrix) <- paste0("V", seq_len(best_k))
  
  vcols <- paste0("V", seq_len(best_k))
  
  # Combine ancestry and metadata
  q <- qmatrix %>%
    mutate(
      sample_id = meta[[sample_col]],
      population = meta[[loc_col]],
      plot_id = meta[[plot_col]]
    ) %>%
    arrange(population, plot_id, sample_id) %>%
    group_by(population) %>%
    mutate(pos = row_number()) %>%
    ungroup()
  
  # Convert to long format
  qlong <- q %>%
    pivot_longer(all_of(vcols), names_to = "Cluster", values_to = "Ancestry") %>%
    mutate(Cluster = factor(Cluster, levels = vcols))
  
  # Calculate plot label positions
  block_df <- q %>%
    count(population, plot_id, name = "n") %>%
    group_by(population) %>%
    mutate(
      start = lag(cumsum(n), default = 0),
      mid = start + (n + 1) / 2
    ) %>%
    ungroup() %>%
    mutate(plot_id = ifelse(plot_id %in% c("SEW28", "SEW29"), "SEW28+29", plot_id)) %>%
    group_by(population, plot_id) %>%
    summarise(mid = mean(mid), .groups = "drop")
  
  # Create admixture plot
  p_admix <- ggplot(qlong, aes(pos, Ancestry, fill = Cluster)) +
    geom_col(width = 1) +
    facet_wrap(~ population, nrow = 1, scales = "free_x") +
    scale_fill_manual(values = setNames(kelly6[seq_len(best_k)], vcols)) +
    scale_x_continuous(breaks = NULL, expand = expansion(mult = c(0, 0))) +
    labs(
      title = paste0("Admixture by location | K = ", best_k, " | best run = ", best_run),
      x = NULL,
      y = "Ancestry coefficient"
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      legend.position = "bottom",
      plot.margin = margin(10, 10, 60, 10)
    ) +
    coord_cartesian(clip = "off") +
    geom_text(
      data = block_df,
      aes(x = mid, y = -0.08, label = plot_id),
      angle = 90,
      vjust = 1,
      size = 2,
      inherit.aes = FALSE
    )
  
  # Save plots
  ggsave(
    paste0("plots/admixture/admixture_K", best_k, "_byLoc.pdf"),
    p_admix,
    width = 12,
    height = 7
  )
  
  ggsave(
    paste0("plots/admixture/admixture_K", best_k, "_byLoc.png"),
    p_admix,
    width = 12,
    height = 7,
    dpi = 300
  )
}