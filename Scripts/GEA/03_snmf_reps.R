#!/usr/bin/env Rscript
# SNMF for one dataset (seedlings or trees)
# K = 1:10, reps = 3

# load library
library(LEA)

# choose dataset
dataset <- "seedlings"   # "seedlings" or "trees"

# input file
lfmm_file <- sprintf("data/lfmm/251020_%s.DR2_08.lfmm", dataset)

# settings
date_tag <- format(Sys.Date(), "%y%m%d")

# run snmf
project <- snmf(
  lfmm_file,
  K = 1:10,
  entropy = TRUE,
  repetitions = 3,
  project = "new",
  project.name = file.path("data/snmf_projects", dataset, paste0(dataset, ".snmfProject"))
)

saveRDS(
  project,
  file.path("rds_objects/snmf", paste0(date_tag, "_SNMF_", dataset, "_K1_10.rds"))
)

# cross-entropy
K.values <- 1:10
ce_list  <- lapply(K.values, function(k) cross.entropy(project, K = k))
ce_min   <- sapply(ce_list, min)
ce_med   <- sapply(ce_list, median)

# choose best K
k_abs <- K.values[which.min(ce_med)]
bestK <- K.values[which(ce_med <= min(ce_med) * 1.01)][1]

# save results
write.csv(
  data.frame(K = K.values, ce_min = ce_min, ce_median = ce_med),
  file.path("plots/snmf", paste0(date_tag, "_snmf_", dataset, "_cross_entropy_K1_10.csv")),
  row.names = FALSE
)

writeLines(
  as.character(bestK),
  file.path("plots/snmf", paste0(date_tag, "_snmf_", dataset, "_bestK.txt"))
)

# plot cross entropy
pdf(
  file.path("plots/snmf", paste0(date_tag, "_snmf_", dataset, "_cross_entropy_K1_10.pdf")),
  width = 6,
  height = 5
)

plot(
  K.values, ce_med,
  type = "b", pch = 16, cex = 0.9,
  xlab = "K",
  ylab = "Cross-entropy (median of 3 runs)",
  main = paste("SNMF cross-entropy:", dataset)
)

points(K.values, ce_min, pch = 1, cex = 0.9)
abline(v = bestK, lty = 2)
abline(v = k_abs, lty = 3)

legend(
  "topright",
  legend = c(
    paste0("chosen K = ", bestK),
    paste0("absolute min median K = ", k_abs),
    "median CE",
    "min CE"
  ),
  lty = c(2, 3, NA, NA),
  pch = c(NA, NA, 16, 1),
  bty = "n"
)

dev.off()