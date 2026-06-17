#!/usr/bin/env Rscript

library(data.table)
library(dplyr)
library(stringr)
library(geosphere)

date_tag <- format(Sys.Date(), "%y%m%d")

meta_file <- "data/250711_metadata_filtered_all.csv"
env_file  <- "data/2023_growing_season_means_chosen_vars_no_outliers.csv"
fst_dir   <- "plots/fst"
out_dir   <- "results/IBE"

plot_col <- "EP_Plot_ID"
lon_col  <- "Longitude_Dec_Plotcenter"
lat_col  <- "Latitude_Dec_Plotcenter"

env_cols <- c(
  "precipitation_radolan",
  "precipitation_radolan_rain_days",
  "rH_200",
  "SM_10",
  "Ta_200_max"
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# plot metadata + scaled environment
plots <- fread(meta_file) %>%
  select(Location, all_of(plot_col), all_of(lon_col), all_of(lat_col)) %>%
  distinct() %>%
  left_join(
    fread(env_file) %>%
      select(all_of(c(plot_col, env_cols))) %>%
      distinct(),
    by = plot_col
  ) %>%
  mutate(across(all_of(c(lon_col, lat_col, env_cols)), as.numeric)) %>%
  filter(
    !is.na(.data[[lon_col]]),
    !is.na(.data[[lat_col]]),
    if_all(all_of(env_cols), ~ !is.na(.))
  ) %>%
  mutate(across(all_of(env_cols), ~ as.numeric(scale(.x))))

# FST file overview
fst_info <- data.frame(
  file = list.files(fst_dir, "\\.windowed\\.weir\\.fst$", full.names = TRUE)
) %>%
  mutate(
    base = basename(file),
    plot1  = str_match(base, "^(.+?)_(trees|seedlings)_vs_(.+?)_(trees|seedlings)\\.windowed\\.weir\\.fst$")[, 2],
    stage1 = str_match(base, "^(.+?)_(trees|seedlings)_vs_(.+?)_(trees|seedlings)\\.windowed\\.weir\\.fst$")[, 3],
    plot2  = str_match(base, "^(.+?)_(trees|seedlings)_vs_(.+?)_(trees|seedlings)\\.windowed\\.weir\\.fst$")[, 4],
    stage2 = str_match(base, "^(.+?)_(trees|seedlings)_vs_(.+?)_(trees|seedlings)\\.windowed\\.weir\\.fst$")[, 5]
  ) %>%
  filter(!is.na(plot1), stage1 == stage2) %>%
  transmute(file, plot1, plot2, stage = stage1)

# summarize FST per plot pair
fst_sum <- bind_rows(lapply(seq_len(nrow(fst_info)), function(i) {
  x <- fst_info[i, ]
  fst <- fread(x$file) %>% filter(!is.na(WEIGHTED_FST))
  if (nrow(fst) == 0) return(NULL)
  
  data.frame(
    plot1 = x$plot1,
    plot2 = x$plot2,
    stage = x$stage,
    n_windows = nrow(fst),
    mean_fst = mean(fst$WEIGHTED_FST),
    median_fst = median(fst$WEIGHTED_FST),
    max_fst = max(fst$WEIGHTED_FST)
  )
})) %>%
  mutate(a = pmin(plot1, plot2), b = pmax(plot1, plot2)) %>%
  distinct(a, b, stage, .keep_all = TRUE) %>%
  select(-a, -b)

# join plot information and calculate distances
ibe <- fst_sum %>%
  left_join(
    plots %>% rename(plot1 = !!plot_col, Location1 = Location, lon1 = !!lon_col, lat1 = !!lat_col),
    by = "plot1"
  ) %>%
  left_join(
    plots %>% rename(plot2 = !!plot_col, Location2 = Location, lon2 = !!lon_col, lat2 = !!lat_col),
    by = "plot2",
    suffix = c(".x", ".y")
  ) %>%
  mutate(
    same_region = Location1 == Location2,
    geo_dist_km = distHaversine(cbind(lon1, lat1), cbind(lon2, lat2)) / 1000,
    env_dist = sqrt(rowSums(
      (as.matrix(select(., paste0(env_cols, ".x"))) -
         as.matrix(select(., paste0(env_cols, ".y"))))^2
    ))
  ) %>%
  select(
    stage, plot1, plot2, Location1, Location2, same_region,
    geo_dist_km, env_dist, mean_fst, median_fst, max_fst, n_windows
  )

# save all plots for IBD/IBE
fwrite(ibe %>% filter(stage == "trees"),
       file.path(out_dir, paste0(date_tag, "_IBE_trees_allplots.csv")))

fwrite(ibe %>% filter(stage == "seedlings"),
       file.path(out_dir, paste0(date_tag, "_IBE_seedlings_allplots.csv")))

# save within-region files for FST only
fwrite(ibe %>% filter(stage == "trees", same_region),
       file.path(out_dir, paste0(date_tag, "_IBE_trees_within_region.csv")))

fwrite(ibe %>% filter(stage == "seedlings", same_region),
       file.path(out_dir, paste0(date_tag, "_IBE_seedlings_within_region.csv")))