# libs
suppressPackageStartupMessages({
  library(admixr)
  library(data.table)
  library(ggplot2)
})

# inputs
prefix   <- "data/dstat_qroasm_locstage"   # eigenstrat prefix
outgroup <- "Qro"
date_tag <- format(Sys.Date(), "%y%m%d")

# load data
snps <- eigenstrat(prefix)

# run D tests
pops_tree <- c("ALB_tree","HAI_tree","SCH_tree")
pops_seed <- c("ALB_seedling","HAI_seedling","SCH_seedling")

d_tree <- rbindlist(lapply(pops_tree, function(W) {
  rbindlist(lapply(setdiff(pops_tree, W), function(X) {
    Y <- setdiff(pops_tree, c(W, X))
    as.data.table(d(W = W, X = X, Y = Y, Z = outgroup, data = snps))
  }))
}), fill = TRUE)

d_seed <- rbindlist(lapply(pops_seed, function(W) {
  rbindlist(lapply(setdiff(pops_seed, W), function(X) {
    Y <- setdiff(pops_seed, c(W, X))
    as.data.table(d(W = W, X = X, Y = Y, Z = outgroup, data = snps))
  }))
}), fill = TRUE)

# tidy labels
d_tree[, pair := paste(pmin(W, X), pmax(W, X), sep = "|")]
d_tree <- unique(d_tree, by = c("pair","Y"))
d_tree[, label := paste0(gsub("_tree","",W), " | ", gsub("_tree","",X), " vs ", gsub("_tree","",Y))]
d_tree[, sig := abs(Zscore) > 3]

d_seed[, pair := paste(pmin(W, X), pmax(W, X), sep = "|")]
d_seed <- unique(d_seed, by = c("pair","Y"))
d_seed[, label := paste0(gsub("_seedling","",W), " | ", gsub("_seedling","",X), " vs ", gsub("_seedling","",Y))]
d_seed[, sig := abs(Zscore) > 3]

# tree plot
p_tree <- ggplot(d_tree, aes(x = label, y = D, ymin = D - 2*stderr, ymax = D + 2*stderr, color = sig)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_errorbar(width = 0.15) +
  geom_point(size = 2.6) +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "P1 | P2 vs P3", y = "D (ABBA–BABA)", color = "|Z| > 3")

# seed plot
p_seed <- ggplot(d_seed, aes(x = label, y = D, ymin = D - 2*stderr, ymax = D + 2*stderr, color = sig)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_errorbar(width = 0.15) +
  geom_point(size = 2.6) +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "P1 | P2 vs P3", y = "D (ABBA–BABA)", color = "|Z| > 3")

# save plots
dir.create("plots/dstats", recursive = TRUE, showWarnings = FALSE)

ggsave(file.path("plots/dstats", paste0(date_tag, "_dstats_trees.png")),
       p_tree, width = 7, height = 4.5, dpi = 300, bg = "white")
ggsave(file.path("plots/dstats", paste0(date_tag, "_dstats_trees.pdf")),
       p_tree, width = 7, height = 4.5)

ggsave(file.path("plots/dstats", paste0(date_tag, "_dstats_seedlings.png")),
       p_seed, width = 7, height = 4.5, dpi = 300, bg = "white")
ggsave(file.path("plots/dstats", paste0(date_tag, "_dstats_seedlings.pdf")),
       p_seed, width = 7, height = 4.5)