# ===========================================================================
# Bias-corrected monthly bird detection frequency within sentinel site buffers
# One binomial GAM per species, predicted onto a complete monthly grid
# ===========================================================================

# SETUP
# libraries, settings and output directory
rm(list = ls())
gc()

library(tidyverse)
library(mgcv)
library(data.table)
library(sf)

min_year <- 2011

dir.create("output", showWarnings = FALSE, recursive = TRUE)


# DATA PREP
# checklist totals, species detections and buffer coordinates projected to Albers (EPSG:5070)
tot_checklists <- read_csv("data/total_checklist_summary_by_site_time.csv") |>
  mutate(year_month = as.Date(year_month)) |>
  filter(year(year_month) >= min_year)

detections <- read_csv("data/filtered_checklist_summary_by_site_time.csv") |>
  mutate(year_month = as.Date(year_month)) |>
  filter(year(year_month) >= min_year)

sites <- read_csv("data/unique_sites.csv") |>
  filter(!is.na(lon), !is.na(lat)) |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE) |>
  st_transform(5070) |>
  mutate(x_alb = st_coordinates(geometry)[, 1],
         y_alb = st_coordinates(geometry)[, 2]) |>
  st_drop_geometry()

species_list <- unique(detections$scientific_name)
buffer_list  <- unique(tot_checklists$ID)

# ID must be an identical factor in the fitting data and the prediction grid
id_levels <- levels(factor(buffer_list))

# every buffer with checklists should have coordinates, and vice versa
setdiff(buffer_list, sites$ID)   # expect empty
setdiff(sites$ID, buffer_list)   # expect empty

tot_checklists <- tot_checklists |>
  mutate(year = year(year_month),
         month_of_year = month(year_month)) |>
  left_join(sites, by = "ID")

# zero-filled buffer x month x species grid for model fitting
dat <- tot_checklists |>
  select(ID, year_month, year, month_of_year, lon, lat, x_alb, y_alb, tot_n_checklists) |>
  crossing(scientific_name = species_list) |>
  left_join(detections, by = c("ID", "year_month", "scientific_name")) |>
  mutate(n_detections = replace_na(n_detections, 0),
         ID = factor(ID, levels = id_levels)) |>
  filter(!is.na(x_alb), !is.na(y_alb))

# complete monthly grid for prediction, including months with no checklist effort
month_seq <- seq(as.Date(paste0(min_year, "-01-01")),
                 max(tot_checklists$year_month), by = "month")

full_grid <- sites |>
  filter(ID %in% buffer_list) |>
  mutate(ID = factor(ID, levels = id_levels)) |>
  crossing(year_month = month_seq) |>
  mutate(year = year(year_month), month_of_year = month(year_month)) |>
  crossing(scientific_name = species_list)


# SPECIES MODEL FITS
# response is detections out of total checklists, so buffer-months with more effort carry more weight;
# cyclic month smooth, year trend, regional spatial smooth and a buffer random intercept
fit_one_species <- function(sp) {
  bam(cbind(n_detections, tot_n_checklists - n_detections) ~
        s(month_of_year, bs = "cc", k = 12) + s(year) +
        s(x_alb, y_alb, k = 100) + s(ID, bs = "re"),
      family = binomial,
      knots = list(month_of_year = c(0.5, 12.5)),
      data = filter(dat, scientific_name == sp))
}

fits <- map(species_list, quietly(fit_one_species)) |> set_names(species_list)

# species that threw a fitting warning
species_list[map_lgl(fits, ~ length(.x$warnings) > 0)]

models <- map(fits, "result")

# basis dimension check for every species, not only those that warned
k_diagnostics <- map(models, k.check) |>
  map(as_tibble, rownames = "term") |>
  bind_rows(.id = "scientific_name")

k_diagnostics |> filter(`p-value` < 0.05)


# PREDICTION
# smoothed detection frequency and 95% CI for every buffer x month x species
predict_one_species <- function(sp) {
  grid_sp <- filter(full_grid, scientific_name == sp)
  pred <- predict(models[[sp]], newdata = grid_sp, se.fit = TRUE)

  grid_sp |>
    left_join(filter(dat, scientific_name == sp) |>
                select(ID, year_month, tot_n_checklists, n_detections),
              by = c("ID", "year_month")) |>
    mutate(raw_freq      = n_detections / tot_n_checklists,
           smoothed_freq = plogis(pred$fit),
           ci_lower      = plogis(pred$fit - 1.96 * pred$se.fit),
           ci_upper      = plogis(pred$fit + 1.96 * pred$se.fit))
}

det_freq_monthly <- map(species_list, predict_one_species) |>
  bind_rows() |>
  select(ID, scientific_name, year, month_of_year, tot_n_checklists,
         n_detections, raw_freq, smoothed_freq, ci_lower, ci_upper)

# complete grid, no duplicates, raw_freq missing only where there was no effort
nrow(det_freq_monthly) ==
  n_distinct(det_freq_monthly$ID) * n_distinct(det_freq_monthly$scientific_name) * length(month_seq)
det_freq_monthly |> filter(tot_n_checklists == 0 | is.na(tot_n_checklists)) |> pull(raw_freq) |> unique()
sum(is.na(det_freq_monthly$smoothed_freq))   # expect 0


# SAVE OUTPUT
# trait-group aggregation is done in 08_model_selection.R, after the species screen
fwrite(det_freq_monthly, file.path("output", "bias_corrected_detection_frequency_monthly.csv"))
