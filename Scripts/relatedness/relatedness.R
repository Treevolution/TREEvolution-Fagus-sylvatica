#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(vcfR)
  library(related)
  library(dplyr)
  library(ggplot2)
})

date_tag <- format(Sys.Date(), "%y%m%d")

vcf_file  <- "data/250711_filtered_maf005_all.DR2_08.bim.indep.vcf.gz"
meta_file <- "data/250711_metadata_filtered_all.csv"
out_dir   <- "plots/relatedness"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Prepare related input

vcf <- read.vcfR(vcf_file)

gt <- extract.gt(vcf, return.alleles = FALSE)
gt[gt == "./."] <- NA

# Convert genotype strings to allele columns
alleles <- do.call(
  cbind,
  lapply(seq_len(ncol(gt)), function(i) {
    x <- gt[, i]
    a <- do.call(rbind, strsplit(ifelse(is.na(x), "NA/NA", x), "/"))
    matrix(as.numeric(a), ncol = 2)
  })
)

alleles <- as.data.frame(alleles)
rownames(alleles) <- colnames(gt)

# related package coding: missing = 0, allele 0 = 1, allele 1 = 2
rel_input <- alleles
rel_input[rel_input == 0] <- 1
rel_input[rel_input == 1] <- 2
rel_input[is.na(rel_input)] <- 0

infile <- file.path(out_dir, paste0(date_tag, "_related_input.txt"))

write.table(
  rel_input, infile,
  sep = "\t", quote = FALSE,
  row.names = TRUE, col.names = FALSE
)

# Relatedness

gdata <- readgenotypedata(infile)

rel <- coancestry(gdata$gdata, wang = 1)
save(rel, file = file.path(out_dir, paste0(date_tag, "_rel_results.RData")))

rel_tab <- rel$relatedness

write.csv(
  rel_tab,
  file.path(out_dir, paste0(date_tag, "_relatedness_matrix_all_pairs.csv")),
  row.names = FALSE
)

# True parent-offspring pairs

meta <- read.csv(meta_file) %>%
  select(sample_ID, new_sample_number, Location) %>%
  mutate(pair_key = sub("^[st]", "", sample_ID))

true_pairs <- meta %>%
  filter(pair_key %in% names(which(table(pair_key) == 2))) %>%
  group_by(pair_key) %>%
  summarise(
    parent = new_sample_number[grepl("^t", sample_ID)],
    offspring = new_sample_number[grepl("^s", sample_ID)],
    Location = Location[grepl("^t", sample_ID)],
    .groups = "drop"
  )

# Add relatedness

get_wang <- function(p, o) {
  i <- which(
    (rel_tab$ind1.id == p & rel_tab$ind2.id == o) |
      (rel_tab$ind1.id == o & rel_tab$ind2.id == p)
  )
  ifelse(length(i) == 1, rel_tab$wang[i], NA_real_)
}

true_pairs <- true_pairs %>%
  rowwise() %>%
  mutate(relatedness = get_wang(parent, offspring)) %>%
  ungroup()

# Random pairs

set.seed(1)

rand_pairs <- true_pairs %>%
  filter(!is.na(Location)) %>%
  group_by(Location) %>%
  mutate(offspring = sample(offspring)) %>%
  ungroup() %>%
  rowwise() %>%
  mutate(relatedness = get_wang(parent, offspring)) %>%
  ungroup()

df_plot <- bind_rows(
  true_pairs %>% transmute(Group = "PO", relatedness),
  rand_pairs %>% transmute(Group = "Random", relatedness)
) %>%
  filter(!is.na(relatedness))

w <- wilcox.test(relatedness ~ Group, data = df_plot, exact = FALSE)

# Plots

colors_region <- c(ALB = "#C10020", HAI = "#FFB300", SCH = "#803E75")
colors_group  <- c(PO = "#A6BDD7", Random = "#00538A")

p1 <- ggplot(true_pairs, aes(Location, relatedness, fill = Location)) +
  geom_violin(trim = FALSE, alpha = 0.7) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.6) +
  scale_fill_manual(values = colors_region) +
  coord_cartesian(ylim = c(0, 0.7)) +
  labs(
    title = "Parent–Offspring Relatedness by Region",
    x = "Region",
    y = "Wang relatedness (r)"
  ) +
  theme_classic() +
  theme(legend.position = "none")

ggsave(
  file.path(out_dir, paste0(date_tag, "_PO_relatedness_by_region.png")),
  p1, width = 6, height = 6, dpi = 300
)

p2 <- ggplot(df_plot, aes(Group, relatedness, fill = Group)) +
  geom_violin(trim = FALSE, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.6) +
  scale_fill_manual(values = colors_group) +
  coord_cartesian(ylim = c(0, 0.7)) +
  labs(
    title = "Parent–Offspring vs Random Pair Relatedness",
    subtitle = paste0("Wilcoxon p = ", signif(w$p.value, 2)),
    x = NULL,
    y = "Wang relatedness (r)"
  ) +
  theme_classic()

ggsave(
  file.path(out_dir, paste0(date_tag, "_PO_vs_random_relatedness.png")),
  p2, width = 6, height = 6, dpi = 300
)