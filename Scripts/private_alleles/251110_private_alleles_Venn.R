library(eulerr)
library(Polychrome)
library(grid)

# Create output folder
dir.create("plots", showWarnings = FALSE)

# Colors
mypal <- kelly.colors(22)
fills <- edges <- unname(mypal[c(7, 3, 4)])

# Format counts
format_dots <- function(x) formatC(x, format = "d", big.mark = ",")

# Trees

# Region counts
vals <- c(
  "ALB_AD"               = 27345,
  "HAI_AD"               = 9080,
  "SCH_AD"               = 12044,
  "ALB_AD&HAI_AD"        = 4917429 - 4902255,
  "ALB_AD&SCH_AD"        = 4916939 - 4902255,
  "HAI_AD&SCH_AD"        = 4936301 - 4902255,
  "ALB_AD&HAI_AD&SCH_AD" = 4902255
)

# Fit Venn diagram
fit <- euler(vals^0.19, shape = "ellipse", proportional = TRUE)

# Save PNG
png(
  "plots/venn_diagram_allele_counts_trees.png",
  width = 4000, height = 2000, res = 300
)

plot(
  fit,
  fills = list(fill = fills, alpha = 0.7),
  edges = list(col = edges, lwd = 2),
  labels = FALSE,
  quantities = list(
    labels = format_dots(vals),
    type = "counts",
    cex = 2.5
  ),
  legend = list(labels = c("ALB", "HAI", "SCH")),
  margins = c(0.05, 2, 0.05, 0.05)
)

dev.off()

# Save PDF
pdf(
  "plots/venn_diagram_allele_counts_trees.pdf",
  width = 12, height = 7
)

plot(
  fit,
  fills = list(fill = fills, alpha = 0.7),
  edges = list(col = edges, lwd = 2),
  labels = FALSE,
  quantities = list(
    labels = format_dots(vals),
    type = "counts",
    cex = 2.5
  ),
  legend = list(labels = c("ALB", "HAI", "SCH")),
  margins = c(0.05, 2, 0.05, 0.05)
)

dev.off()


# Seedlings

# Region counts
vals <- c(
  "ALB_SE"               = 23846,
  "HAI_SE"               = 14464,
  "SCH_SE"               = 12723,
  "ALB_SE&HAI_SE"        = 4919173 - 4904744,
  "ALB_SE&SCH_SE"        = 4914230 - 4904744,
  "HAI_SE&SCH_SE"        = 4942325 - 4904744,
  "ALB_SE&HAI_SE&SCH_SE" = 4904744
)

# Fit Venn diagram
fit <- euler(vals^0.19, shape = "ellipse", proportional = TRUE)

# Save PNG
png(
  "plots/venn_diagram_allele_counts_seedl.png",
  width = 4000, height = 2000, res = 300
)

plot(
  fit,
  fills = list(fill = fills, alpha = 0.7),
  edges = list(col = edges, lwd = 2),
  labels = FALSE,
  quantities = list(
    labels = format_dots(vals),
    type = "counts",
    cex = 2.5
  ),
  legend = list(labels = c("ALB", "HAI", "SCH")),
  margins = c(0.05, 2, 0.05, 0.05)
)

dev.off()

# Save PDF
pdf(
  "plots/venn_diagram_allele_counts_seedl.pdf",
  width = 12, height = 7
)

plot(
  fit,
  fills = list(fill = fills, alpha = 0.7),
  edges = list(col = edges, lwd = 2),
  labels = FALSE,
  quantities = list(
    labels = format_dots(vals),
    type = "counts",
    cex = 2.5
  ),
  legend = list(labels = c("ALB", "HAI", "SCH")),
  margins = c(0.05, 2, 0.05, 0.05)
)

dev.off()