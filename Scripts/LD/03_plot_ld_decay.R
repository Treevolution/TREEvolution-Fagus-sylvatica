# load libs
library(data.table) 
library(ggplot2)

# read LD decay
dec <- fread(
  "data/ld_decay_files/260204_SEEDLING_ld_decay_w500kb_bin1bp.tsv",
  header = FALSE,
  col.names = c("chr","dist_bin_bp","mean_r2","n_pairs")
)

# remove header line
dec <- dec[chr != "chr"]

# convert types
dec[, `:=`(
  chr = as.character(chr),
  dist_bin_bp = as.numeric(dist_bin_bp),
  mean_r2 = as.numeric(mean_r2),
  n_pairs = as.numeric(n_pairs),
  dist_kb = as.numeric(dist_bin_bp) / 1000
)]

# keep numeric chromosomes
dec <- dec[grepl("^[0-9]+$", chr)]

# order chromosomes
dec[, chr := factor(chr, levels = sort(unique(as.integer(chr))))]

# x axis setup
xmax_kb <- 500

# mean LD per distance
dec_mean <- dec[dist_kb <= xmax_kb,
                .(mean_r2 = mean(mean_r2, na.rm = TRUE)),
                by = dist_kb][order(dist_kb)]

# y axis limit
ymax_mean_r2 <- 0.5

# mark r2 at 5 kb
x_fix <- 5
y_at_5kb <- dec_mean[
  dist_kb == dist_kb[which.min(abs(dist_kb - x_fix))],
  mean_r2
]

# LD plot
p_mean <- ggplot(dec_mean, aes(x = dist_kb, y = mean_r2)) +
  geom_line(linewidth = 1.1, colour = "black") +
  geom_vline(xintercept = 5, colour = "red",
             linewidth = 0.9, linetype = "dashed") +
  geom_hline(yintercept = y_at_5kb, colour = "red",
             linewidth = 0.9, linetype = "dashed") +
  annotate(
    "text",
    x = xmax_kb * 0.65,
    y = ymax_mean_r2 * 0.9,
    label = paste0("r² at 5 kb ≈ ", round(y_at_5kb, 2)),
    colour = "black",
    size = 3.6
  ) +
  scale_x_continuous(
    breaks = seq(0, xmax_kb, by = 50),
    limits = c(0, xmax_kb),
    expand = c(0.01, 0)
  ) +
  scale_y_continuous(
    breaks = seq(0, ymax_mean_r2, by = 0.1),
    limits = c(0, ymax_mean_r2)
  ) +
  labs(
    x = "Distance (kb)",
    y = expression(LD~(r^2))
  ) +
  theme_classic()

# save LD decay plot
ggsave(
  filename = "plots/ld/260204_seedlings_LD_decay_binning_1bp_5kbmarked.png",
  plot = p_mean,
  width = 7,
  height = 5,
  units = "in",
  dpi = 300
)