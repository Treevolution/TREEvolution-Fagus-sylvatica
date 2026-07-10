library(dplyr)
library(lme4)
library(lmerTest)
library(glmmTMB)
library(ggplot2)

# 1. Settings and data preparation

# set date
date_tag <- format(Sys.Date(), "%y%m%d")

# read and prepare data
dat <- read.csv("exports/250616_morpho_data_with_survival.csv") %>%
  filter(!is.na(survived), !is.na(Location), !is.na(plotID)) %>%
  mutate(
    survived = factor(
      survived,
      levels = c("yes", "no"),
      labels = c("alive", "dead")
    ),
    Location = factor(Location),
    plotID = factor(plotID)
  )

# define all traits
all_traits <- c(
  "chlorophyll.content", "leaf.area", "SLA", "h.cot",
  "h.first.scar", "h.apical", "stem.diam",
  "DIFN", "leaf.thickness", "Herbivory", "number.of.leaves"
)


# 2. Residual plots for all traits

# loop over all traits
for (trait in all_traits) {
  
  # remove missing values
  df <- dat %>%
    filter(!is.na(.data[[trait]]))
  
  # fit preliminary LMM
  mod <- lmer(
    reformulate("survived + (1 | Location/plotID)", response = trait),
    data = df
  )
  
  # save residual plots
  png(
    paste0(
      "plots/residuals/", date_tag, "_",
      trait, "_LMM_residuals.png"
    ),
    width = 1800,
    height = 900,
    res = 200
  )
  
  # plot residuals and Q-Q plot
  par(mfrow = c(1, 2))
  
  plot(
    fitted(mod),
    resid(mod),
    main = trait,
    xlab = "Fitted values",
    ylab = "Residuals"
  )
  
  abline(h = 0, lty = 2)
  
  qqnorm(
    resid(mod),
    main = paste("Normal Q-Q plot:", trait)
  )
  
  qqline(resid(mod))
  
  dev.off()
}

# define traits with approximately normal residuals
normal_traits <- c(
  "chlorophyll.content", "leaf.area", "SLA", "h.cot",
  "h.first.scar", "h.apical", "stem.diam", "DIFN"
)


# 3. LMMs for traits with approximately normal residuals

# create empty results table
lmm_results <- data.frame()

# fit LMMs for all normal traits
for (trait in normal_traits) {
  
  # remove missing values
  df <- dat %>%
    filter(!is.na(.data[[trait]]))
  
  # fit LMM
  mod <- lmer(
    reformulate("survived + (1 | Location/plotID)", response = trait),
    data = df
  )
  
  # extract model results
  co <- summary(mod)$coefficients["surviveddead", ]
  an <- anova(mod)
  
  # add results to table
  lmm_results <- bind_rows(
    lmm_results,
    data.frame(
      trait = trait,
      model = "LMM",
      distribution = "Gaussian",
      estimate = co["Estimate"],
      SE = co["Std. Error"],
      df = co["df"],
      statistic = co["t value"],
      p_value = an["survived", "Pr(>F)"],
      n = nobs(mod)
    )
  )
}


# 4. GLMMs for non-normal traits

# prepare leaf-thickness data
df_leaf <- dat %>%
  filter(!is.na(leaf.thickness), leaf.thickness > 0)

# fit Gamma GLMM for leaf thickness
mod_leaf <- glmmTMB(
  leaf.thickness ~ survived + (1 | Location/plotID),
  family = Gamma(link = "log"),
  data = df_leaf
)

# prepare herbivory data
df_herb <- dat %>%
  filter(!is.na(Herbivory), Herbivory < 100) %>%
  mutate(Herbivory = Herbivory / 100)

# fit zero-inflated Beta GLMM for herbivory
mod_herb <- glmmTMB(
  Herbivory ~ survived + (1 | Location/plotID),
  ziformula = ~ survived + (1 | Location/plotID),
  family = beta_family(link = "logit"),
  data = df_herb
)

# prepare leaf-count data
df_leaves <- dat %>%
  filter(!is.na(number.of.leaves))

# fit negative-binomial GLMM for leaf number
mod_leaves <- glmmTMB(
  number.of.leaves ~ survived + (1 | Location/plotID),
  family = nbinom2(link = "log"),
  data = df_leaves
)

# extract conditional coefficients
co_leaf <- summary(mod_leaf)$coefficients$cond["surviveddead", ]
co_leaves <- summary(mod_leaves)$coefficients$cond["surviveddead", ]
co_herb_cond <- summary(mod_herb)$coefficients$cond["surviveddead", ]

# extract zero-inflation coefficient
co_herb_zi <- summary(mod_herb)$coefficients$zi["surviveddead", ]

# create GLMM results table
glmm_results <- data.frame(
  trait = c(
    "leaf.thickness",
    "number.of.leaves",
    "Herbivory",
    "Herbivory"
  ),
  model = c(
    "GLMM",
    "GLMM",
    "Zero-inflated GLMM",
    "Zero-inflated GLMM"
  ),
  distribution = c(
    "Gamma",
    "Negative binomial",
    "Beta",
    "Binomial"
  ),
  model_part = c(
    "conditional",
    "conditional",
    "conditional",
    "zero-inflation"
  ),
  estimate = c(
    co_leaf["Estimate"],
    co_leaves["Estimate"],
    co_herb_cond["Estimate"],
    co_herb_zi["Estimate"]
  ),
  SE = c(
    co_leaf["Std. Error"],
    co_leaves["Std. Error"],
    co_herb_cond["Std. Error"],
    co_herb_zi["Std. Error"]
  ),
  statistic = c(
    co_leaf["z value"],
    co_leaves["z value"],
    co_herb_cond["z value"],
    co_herb_zi["z value"]
  ),
  p_value = c(
    co_leaf["Pr(>|z|)"],
    co_leaves["Pr(>|z|)"],
    co_herb_cond["Pr(>|z|)"],
    co_herb_zi["Pr(>|z|)"]
  ),
  n = c(
    nobs(mod_leaf),
    nobs(mod_leaves),
    nobs(mod_herb),
    nobs(mod_herb)
  )
)


# 5. Save model results

# save LMM results
write.csv(
  lmm_results,
  paste0("exports/", date_tag, "_LMM_results_all_locations.csv"),
  row.names = FALSE
)

# save GLMM results
write.csv(
  glmm_results,
  paste0("exports/", date_tag, "_GLMM_results_all_locations.csv"),
  row.names = FALSE
)

# Kelly colors
surv_cols <- c(
  alive = "#008856",
  dead  = "#654522"
)

for (trait in all_traits) {
  
  df_trait <- dat %>%
    filter(!is.na(.data[[trait]])) %>%
    mutate(
      Region = recode(
        as.character(Location),
        "AEW" = "ALB",
        "HEW" = "HAI",
        "SEW" = "SCH"
      ),
      Region = factor(Region, levels = c("ALB", "HAI", "SCH"))
    )
  
  p <- ggplot(
    df_trait,
    aes(
      x = survived,
      y = .data[[trait]],
      fill = survived
    )
  ) +
    geom_violin(trim = FALSE, alpha = 0.6) +
    geom_boxplot(width = 0.15, outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 1, alpha = 0.7) +
    facet_wrap(~Region) +
    scale_fill_manual(values = surv_cols) +
    theme_classic(base_size = 16) +
    labs(
      title = trait_labels[[trait]],
      x = "",
      y = trait_units[[trait]]
    ) +
    theme(
      legend.position = "none",
      strip.background = element_blank(),
      strip.text = element_text(face = "bold")
    )
  
  ggsave(
    paste0(
      "plots/violin_plots/",
      date_tag,
      "_violin_survival_",
      trait,
      ".pdf"
    ),
    plot = p,
    width = 8,
    height = 5
  )
}
