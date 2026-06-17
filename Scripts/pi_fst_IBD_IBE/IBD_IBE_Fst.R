#!/usr/bin/env Rscript

library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)

# Date tag
date_tag <- format(Sys.Date(), "%y%m%d")

# Input files
files_all <- c(
  trees = "260409_IBE_trees_allplots.csv",
  seedlings = "260409_IBE_seedlings_allplots.csv"
)

files_wr <- c(
  trees = "260410_IBE_trees_within_region.csv",
  seedlings = "260410_IBE_seedlings_within_region.csv"
)

# Colors
region_cols <- c(
  ALB = "#BE0032",
  HAI = "#F3C300",
  SCH = "#875692"
)

# Read all-plot FST data
dat_all <- bind_rows(lapply(names(files_all), function(x) {
  fread(files_all[[x]]) %>%
    mutate(stage = x) %>%
    filter(is.finite(mean_fst), is.finite(env_dist), is.finite(geo_dist_km))
}))

# Read within-region FST data
dat_wr <- bind_rows(lapply(names(files_wr), function(x) {
  fread(files_wr[[x]]) %>%
    mutate(stage = x) %>%
    filter(same_region == TRUE, is.finite(mean_fst))
}))

# Set factor order
dat_all$stage <- factor(dat_all$stage, levels = c("trees", "seedlings"))
dat_wr$stage <- factor(dat_wr$stage, levels = c("trees", "seedlings"))
dat_wr$Location1 <- factor(dat_wr$Location1, levels = c("ALB", "HAI", "SCH"))

# Spearman labels
lab_all_env <- dat_all %>%
  group_by(stage) %>%
  summarise(
    label = paste0(
      "Spearman r = ", sprintf("%.3f", cor.test(mean_fst, env_dist, method = "spearman")$estimate),
      "\np = ", sprintf("%.3g", cor.test(mean_fst, env_dist, method = "spearman")$p.value)
    ),
    .groups = "drop"
  )

lab_all_geo <- dat_all %>%
  group_by(stage) %>%
  summarise(
    label = paste0(
      "Spearman r = ", sprintf("%.3f", cor.test(mean_fst, geo_dist_km, method = "spearman")$estimate),
      "\np = ", sprintf("%.3g", cor.test(mean_fst, geo_dist_km, method = "spearman")$p.value)
    ),
    .groups = "drop"
  )

# IBE plot
p_all_env <- ggplot(dat_all, aes(env_dist, mean_fst)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = FALSE) +
  facet_wrap(~stage, ncol = 2) +
  geom_text(
    data = lab_all_env,
    aes(x = Inf, y = Inf, label = label),
    inherit.aes = FALSE,
    hjust = 1.05,
    vjust = 1.1,
    size = 3.2
  ) +
  theme_classic() +
  labs(
    x = "Environmental distance",
    y = expression("Genetic distance (" * F[ST] * ")")
  )

# IBD plot
p_all_geo <- ggplot(dat_all, aes(geo_dist_km, mean_fst)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = FALSE) +
  facet_wrap(~stage, ncol = 2) +
  geom_text(
    data = lab_all_geo,
    aes(x = Inf, y = Inf, label = label),
    inherit.aes = FALSE,
    hjust = 1.05,
    vjust = 1.1,
    size = 3.2
  ) +
  theme_classic() +
  labs(
    x = "Geographic distance (km)",
    y = expression("Genetic distance (" * F[ST] * ")")
  )

# Match plot pairs and calculate delta FST
fst_delta <- dat_wr %>%
  mutate(pair_id = paste(pmin(plot1, plot2), pmax(plot1, plot2), sep = "_")) %>%
  select(Location1, pair_id, stage, mean_fst) %>%
  pivot_wider(names_from = stage, values_from = mean_fst) %>%
  filter(!is.na(trees), !is.na(seedlings)) %>%
  mutate(delta_fst = seedlings - trees)

# Delta FST plot
p_delta_fst <- ggplot(
  fst_delta,
  aes(x = Location1, y = delta_fst, color = Location1)
) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_boxplot(width = 0.6, outlier.shape = NA, color = "black", fill = "white") +
  geom_jitter(width = 0.12, alpha = 0.7, size = 2) +
  scale_color_manual(values = region_cols) +
  theme_classic() +
  labs(
    x = NULL,
    y = expression(Delta*F[ST]~"(young cohort - mature trees)")
  ) +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 20, color = "black"),
    axis.title = element_text(size = 20, face = "bold")
  )

# Save plots
ggsave(paste0(date_tag, "_IBE_allplots_trees_seedlings.png"), p_all_env, width = 8, height = 6, dpi = 300)
ggsave(paste0(date_tag, "_IBD_allplots_trees_seedlings.png"), p_all_geo, width = 8, height = 6, dpi = 300)
ggsave(paste0(date_tag, "_delta_fst_young_minus_trees_by_region.png"), p_delta_fst, width = 8, height = 6, dpi = 300)

ggsave(paste0(date_tag, "_IBE_allplots_trees_seedlings.pdf"), p_all_env, width = 8, height = 6)
ggsave(paste0(date_tag, "_IBD_allplots_trees_seedlings.pdf"), p_all_geo, width = 8, height = 6)
ggsave(paste0(date_tag, "_delta_fst_young_minus_trees_by_region.pdf"), p_delta_fst, width = 8, height = 6)