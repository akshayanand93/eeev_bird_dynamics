# ===========================================================================
# EEEV seroconversion and bird detection: three global models (2012-2019)
# climate + land cover, + trait-group detection, + species-level detection
# each model: VIF screen -> backward AIC selection -> final AR1 beta-binomial fit
# ===========================================================================

# SETUP
# libraries, input data and output directories
rm(list = ls())
gc()

library(tidyverse)
library(sf)
library(fmesher)
library(sdmTMB)
library(glmmTMB)
library(performance)
library(future)
library(furrr)
library(flextable)

det_freq_monthly <- read_csv("output/bias_corrected_detection_frequency_monthly.csv")
dat_eeev <- read_rds("data/eeev_env_covs_filter.rds")
domain   <- read_rds("data/fl_poly_trim.rds") |> st_make_valid()

out_dir <- "output"
fig_dir <- "figures"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

model_labels <- c("Climate", "Trait group", "Species level")


# SPECIES AND TRAIT GROUPS
# 12 candidate hosts; wood thrush is dropped because it was reported on more than 1% of checklists
# in only 4.2% of site-months, which left its effect inestimable (all other species >= 28%)
species_traits <- tribble(
  ~scientific_name,        ~sp_code,       ~trait_group,
  "Vireo olivaceus",       "vireo",        "spring migrant",
  "Turdus migratorius",    "robin",        "fall migrant",
  "Sayornis phoebe",       "phoebe",       "fall migrant",
  "Hylocichla mustelina",  "woodthrush",   "fall migrant",
  "Setophaga coronata",    "yrwarbler",    "fall migrant",
  "Catharus guttatus",     "hermitthrush", "fall migrant",
  "Cardinalis cardinalis", "cardinal",     "resident",
  "Geothlypis trichas",    "yellowthroat", "resident",
  "Vireo griseus",         "wevireo",      "resident",
  "Butorides virescens",   "greenheron",   "resident",
  "Setophaga pinus",       "pinewarbler",  "resident",
  "Nycticorax nycticorax", "nightheron",   "resident"
) |>
  filter(sp_code != "woodthrush")

nrow(species_traits)   # 11

# a priori lags by migratory strategy
group_lags <- tribble(
  ~trait_group,     ~n_lag,
  "resident",       0,
  "resident",       2,
  "fall migrant",   3,
  "fall migrant",   5,
  "spring migrant", 1,
  "spring migrant", 3
)

# every site x species series must be complete, since lag() works by row position
det_freq_monthly |>
  count(ID, scientific_name) |>
  count(n, name = "n_series")


# BIRD PREDICTORS
# species-level lags (11 species x 2 lags) and trait-group lags (geometric mean of the same 11 species)
dat_bird_species <- det_freq_monthly |>
  inner_join(species_traits, by = "scientific_name") |>
  inner_join(group_lags, by = "trait_group", relationship = "many-to-many") |>
  arrange(ID, sp_code, n_lag, year, month_of_year) |>
  group_by(ID, sp_code, n_lag) |>
  mutate(value = lag(smoothed_freq, first(n_lag)),
         term = paste0(sp_code, "_lag", n_lag)) |>
  ungroup() |>
  select(ID, year, month_of_year, term, value) |>
  pivot_wider(names_from = term, values_from = value)

dat_bird_trait <- det_freq_monthly |>
  inner_join(species_traits |> select(scientific_name, trait_group), by = "scientific_name") |>
  group_by(ID, year, month_of_year, trait_group) |>
  summarise(geo_mean = exp(mean(log(smoothed_freq), na.rm = TRUE)), .groups = "drop") |>
  mutate(trait_group = str_replace_all(trait_group, " ", "_")) |>
  pivot_wider(names_from = trait_group, values_from = geo_mean, names_prefix = "geo_mean_") |>
  arrange(ID, year, month_of_year) |>
  group_by(ID) |>
  mutate(geo_mean_resident_lag0       = geo_mean_resident,
         geo_mean_resident_lag2       = lag(geo_mean_resident, 2),
         geo_mean_fall_migrant_lag3   = lag(geo_mean_fall_migrant, 3),
         geo_mean_fall_migrant_lag5   = lag(geo_mean_fall_migrant, 5),
         geo_mean_spring_migrant_lag1 = lag(geo_mean_spring_migrant, 1),
         geo_mean_spring_migrant_lag3 = lag(geo_mean_spring_migrant, 3)) |>
  ungroup() |>
  select(ID, year, month_of_year, ends_with(c("_lag0", "_lag1", "_lag2", "_lag3", "_lag5")))


# TERM SETS
# candidate predictors for the three global models
climate_terms <- c("prcp", "prcp_lag1", "prcp_lag5", "prcp_lag12",
                   "tmax", "tmax_lag1", "tmax_lag6", "tmax_lag12",
                   "tmin", "tmin_lag1", "tmin_lag6", "tmin_lag12",
                   "developed", "forest", "wetlands")
trait_terms   <- setdiff(names(dat_bird_trait),   c("ID", "year", "month_of_year"))
species_terms <- setdiff(names(dat_bird_species), c("ID", "year", "month_of_year"))
bird_cols     <- c(trait_terms, species_terms)

length(trait_terms); length(species_terms)   # 6 and 22


# EEEV DATA
# restrict to 2012-2019 so all lagged bird predictors are complete; weights = testing weeks x 6 chickens
dat_eeev <- dat_eeev |>
  rename(ID = site_id, eee_pos = eeev, prop_pos = eeev_prop) |>
  filter(year >= 2012, year <= 2019) |>
  mutate(weights = testing * 6)

dat_eeev |> filter(is.na(prop_pos) | is.infinite(prop_pos)) |> nrow()                          # expect 0
dat_eeev |> st_drop_geometry() |> filter(abs(prop_pos * weights - eee_pos) > 1e-8) |> nrow()   # expect 0


# JOIN BIRD DATA
# eeev on the left so geometry is kept; bird series start in 2011 so every lag is filled
dat_combined <- dat_eeev |>
  left_join(dat_bird_trait,   by = c("ID", "year", "month" = "month_of_year")) |>
  left_join(dat_bird_species, by = c("ID", "year", "month" = "month_of_year"))

nrow(dat_eeev) == nrow(dat_combined)                                                      # TRUE
dat_combined |> st_drop_geometry() |> filter(if_any(all_of(bird_cols), is.na)) |> nrow()  # expect 0
dat_combined |> st_drop_geometry() |> count(ID, year, month) |> filter(n > 1) |> nrow()   # expect 0


# DOMAIN CHECK
# keep sites inside the Florida polygon
dat_sf <- dat_combined |> st_transform(st_crs(domain))

sites_in_domain <- dat_sf |>
  distinct(ID, .keep_all = TRUE) |>
  select(ID) |>
  filter(lengths(st_within(geometry, st_geometry(domain))) > 0)

nrow(sites_in_domain)   # 476
dat_sf <- dat_sf |> filter(ID %in% sites_in_domain$ID)


# TIME STEPS AND COORDINATES
# monthly time step from Jan 2012, UTM 17N coordinates in km
min_year <- 2012
xy_km <- dat_sf |> st_transform(32617) |> st_coordinates() / 1000

dat_model <- dat_sf |>
  st_drop_geometry() |>
  mutate(time_step = (year - min_year) * 12 + month,
         X = xy_km[, 1],
         Y = xy_km[, 2]) |>
  arrange(year, month)

range(dat_model$time_step)                             # 1 to 96
dat_model |> count(ID) |> count(n, name = "n_sites")   # 470 sites x 96, 6 Sumter sites x 92
setdiff(1:96, dat_model$time_step)                     # integer(0)

# six Sumter sites lack time steps 15, 16, 17 and 19; every step is covered by other sites,
# so the AR1 field needs no extra_time


# BIRD DATA COVERAGE
# raw detection frequency per bird term; every term should clear the species screen
bird_coverage <- dat_model |>
  select(all_of(bird_cols)) |>
  pivot_longer(everything(), names_to = "variable") |>
  group_by(variable) |>
  summarise(p50 = median(value),
            p90 = quantile(value, 0.90),
            max = max(value),
            prop_above_0.01 = mean(value > 0.01),
            prop_above_0.05 = mean(value > 0.05)) |>
  arrange(prop_above_0.01)

bird_coverage |> print(n = Inf)
bird_coverage |> filter(prop_above_0.01 < 0.10)   # expect 0 rows
write_csv(bird_coverage, file.path(out_dir, "bird_coverage.csv"))


# SCALING
# standardize all covariates and keep the parameters for back-transforming response curves
vars_to_scale <- c(names(dat_model)[grepl("^(prcp|tmin|tmax)", names(dat_model))],
                   "developed", "cropland", "natural", "forest", "wetlands", bird_cols)

scaling_params <- dat_model |>
  summarise(across(all_of(vars_to_scale),
                   list(mean = ~mean(.x, na.rm = TRUE), sd = ~sd(.x, na.rm = TRUE)))) |>
  pivot_longer(everything(), names_to = c("variable", "stat"),
               names_pattern = "^(.*)_(mean|sd)$", values_to = "value") |>
  pivot_wider(names_from = stat, values_from = value)

scaling_params |> filter(is.na(mean) | is.na(sd) | sd == 0)   # expect 0 rows

dat_model <- dat_model |>
  mutate(across(all_of(vars_to_scale), ~ (.x - mean(.x, na.rm = TRUE)) / sd(.x, na.rm = TRUE)),
         across(c(year, ID, county), as.factor)) |>
  as.data.frame()

write_rds(dat_model,      file.path(out_dir, "dat_model.rds"))
write_rds(scaling_params, file.path(out_dir, "scaling_params.rds"))


# MESH
# 253-vertex SPDE mesh from site locations in km; the 500-vertex mesh is kept for the sensitivity check
domain_km <- domain |> st_transform(32617)
st_geometry(domain_km) <- st_geometry(domain_km) / 1000

locs <- dat_model |> distinct(ID, X, Y) |> select(X, Y)
max_edge <- max(diff(range(locs$X)), diff(range(locs$Y)))

mesh_253_raw <- fm_mesh_2d(loc = locs, boundary = domain_km, max.edge = c(5, 10) * (max_edge / 15),
                           offset = c(max_edge / 1, max_edge / 20), cutoff = 22)
mesh_500_raw <- fm_mesh_2d(loc = locs, boundary = domain_km, max.edge = c(5, 10) * (max_edge / 15),
                           offset = c(max_edge / 1, max_edge / 20), cutoff = 12)

mesh_sdmtmb     <- make_mesh(data = dat_model, c("X", "Y"), mesh = mesh_253_raw)
mesh_sdmtmb_500 <- make_mesh(data = dat_model, c("X", "Y"), mesh = mesh_500_raw)
mesh_sdmtmb$mesh$n; mesh_sdmtmb_500$mesh$n   # 253 and ~500

write_rds(mesh_sdmtmb,     file.path(out_dir, "mesh_sdmtmb_253.rds"))
write_rds(mesh_sdmtmb_500, file.path(out_dir, "mesh_sdmtmb_500.rds"))
write_rds(domain_km,       file.path(out_dir, "domain_km.rds"))


# MODELLING NOTES
# Likelihood: a beta-binomial is used throughout. Positives clump within site-months (25% of positive
# site-months had 2+ positives vs ~1% expected under a binomial) and beta-binomial fits lowered AIC by
# 33-37 units relative to binomial fits with the same predictors.
# Random effects: a county random intercept was dropped because its variance was estimated at zero.
# Selection: removing a poly(x, 2) term can lower AIC by at most 4, so larger drops are flagged as
# non-converged fits of the larger model.


# HELPER FUNCTIONS
# the VIF screen and backward selection are iterative, so they are written once and called per model
bb_family <- betabinomial(link = "cloglog")

make_formula <- function(vars) {
  as.formula(paste("prop_pos ~", paste0("poly(", vars, ", 2)", collapse = " + "), "+ (1 | ID)"))
}

# drop the highest-VIF term and refit until all VIFs clear the threshold
vif_screen <- function(start_terms, dat, threshold = 10) {
  keep <- start_terms
  drop_log <- tibble(step = integer(), removed = character(), vif = numeric())
  repeat {
    f <- as.formula(paste("cbind(eee_pos, weights - eee_pos) ~",
                          paste0("poly(", keep, ", 2)", collapse = " + "), "+ (1 | ID)"))
    m <- glmmTMB(f, family = betabinomial(link = "cloglog"), data = dat,
                 control = glmmTMBControl(optCtrl = list(iter.max = 1e4, eval.max = 1e4)))
    if (!isTRUE(m$sdr$pdHess)) warning("Non-positive-definite Hessian with ", length(keep), " terms")
    v <- as.data.frame(check_collinearity(m)) |>
      as_tibble() |>
      mutate(term = str_extract(Term, "(?<=poly\\().+?(?=,)")) |>
      arrange(desc(VIF))
    if (v$VIF[1] < threshold) break
    drop_log <- bind_rows(drop_log, tibble(step = nrow(drop_log) + 1L, removed = v$term[1], vif = v$VIF[1]))
    keep <- setdiff(keep, v$term[1])
    message("Dropped ", v$term[1], " (VIF ", round(v$VIF[1], 1), "), ", length(keep), " terms left")
  }
  list(terms = keep, drop_log = drop_log, final_vif = v)
}

# static spatial fit used during selection
fit_sdmtmb <- function(vars, dat, mesh, family = bb_family) {
  tryCatch(
    sdmTMB(make_formula(vars), data = dat, weights = dat$weights, mesh = mesh,
           spatial = "on", spatiotemporal = "off", family = family, reml = FALSE,
           control = sdmTMBcontrol(newton_loops = 1)),
    error = function(e) NULL
  )
}

# workers return only the AIC, to limit memory
fit_removal <- function(var, predictors, dat, mesh, family) {
  m <- fit_sdmtmb(setdiff(predictors, var), dat, mesh, family)
  list(var = var, AIC = if (!is.null(m)) AIC(m) else NA_real_)
}

# fit all single removals in parallel, drop the one that lowers AIC most, repeat
backward_select <- function(start_terms, dat, mesh, family = bb_family) {
  keep <- start_terms
  start_fit <- fit_sdmtmb(keep, dat, mesh, family)
  if (is.null(start_fit)) stop("Starting model failed to fit")
  best <- AIC(start_fit)
  sel_log <- tibble(step = 0L, removed = NA_character_, AIC = best, delta_AIC = 0, impossible_drop = FALSE)
  repeat {
    if (length(keep) == 1) break
    res <- future_map(keep, fit_removal, predictors = keep, dat = dat, mesh = mesh, family = family,
                      .options = furrr_options(seed = TRUE))
    aics <- map_dbl(res, "AIC")
    if (any(is.na(aics))) message(sum(is.na(aics)), " removal fits failed at step ", nrow(sel_log))
    if (all(is.na(aics)) || min(aics, na.rm = TRUE) >= best) break
    i <- which.min(aics)
    delta <- best - aics[i]
    if (delta > 4.01) warning("Removing ", res[[i]]$var, " lowered AIC by ", round(delta, 2),
                              " (> 4): the larger model did not reach its optimum")
    sel_log <- bind_rows(sel_log, tibble(step = nrow(sel_log), removed = res[[i]]$var,
                                         AIC = aics[i], delta_AIC = delta, impossible_drop = delta > 4.01))
    best <- aics[i]
    keep <- setdiff(keep, res[[i]]$var)
    message("Removed ", res[[i]]$var, ", AIC ", round(best, 1), ", ", length(keep), " terms left")
  }
  list(terms = keep, sel_log = sel_log, model = fit_sdmtmb(keep, dat, mesh, family))
}

# final AR1 spatiotemporal fit; threads are set inside each worker
fit_ar1 <- function(formula, dat, mesh, threads, family) {
  library(sdmTMB)
  sdmTMB(formula, data = dat, weights = dat$weights, mesh = mesh,
         time = "time_step", spatial = "off", spatiotemporal = "ar1",
         family = family, reml = FALSE,
         control = sdmTMBcontrol(newton_loops = 1, parallel = threads))
}


# VIF SCREENING
# one screen per global model, threshold VIF < 10
vif_clim    <- vif_screen(climate_terms, dat_model)
vif_trait   <- vif_screen(c(climate_terms, trait_terms), dat_model)
vif_species <- vif_screen(c(climate_terms, species_terms), dat_model)

vif_clim$drop_log;    vif_clim$terms
vif_trait$drop_log;   vif_trait$terms
vif_species$drop_log; vif_species$terms

vif_clim$final_vif    |> select(term, VIF)
vif_trait$final_vif   |> select(term, VIF)
vif_species$final_vif |> select(term, VIF) |> print(n = Inf)

write_rds(list(clim = vif_clim, trait = vif_trait, species = vif_species),
          file.path(out_dir, "vif_screening_bb.rds"))


# BACKWARD SELECTION
# static spatial models on the 253 mesh, starting from each model's VIF-cleared set
plan(multisession, workers = 11)

sel_clim    <- backward_select(vif_clim$terms,    dat_model, mesh_sdmtmb)
sel_trait   <- backward_select(vif_trait$terms,   dat_model, mesh_sdmtmb)
sel_species <- backward_select(vif_species$terms, dat_model, mesh_sdmtmb)

plan(sequential)

sel_clim$sel_log;    sel_clim$terms
sel_trait$sel_log;   sel_trait$terms
sel_species$sel_log; sel_species$terms

# steps where the larger model did not reach its optimum
bind_rows(sel_clim$sel_log, sel_trait$sel_log, sel_species$sel_log) |> filter(impossible_drop)

sanity(sel_clim$model); sanity(sel_trait$model); sanity(sel_species$model)

write_rds(list(clim = sel_clim, trait = sel_trait, species = sel_species),
          file.path(out_dir, "backward_selection_bb.rds"))


# FINAL FORMULAS
f_clim    <- make_formula(sel_clim$terms)
f_trait   <- make_formula(sel_trait$terms)
f_species <- make_formula(sel_species$terms)
f_clim; f_trait; f_species

write_rds(list(clim = f_clim, trait = f_trait, species = f_species),
          file.path(out_dir, "formulas_bb.rds"))


# FINAL AR1 MODELS
# three independent fits in parallel on the 253 mesh
n_threads <- max(1, floor((parallelly::availableCores() - 1) / 3))
plan(multisession, workers = 3)

system.time({
  ar1_fits <- future_map(list(clim = f_clim, trait = f_trait, species = f_species),
                         fit_ar1, dat = dat_model, mesh = mesh_sdmtmb,
                         threads = n_threads, family = bb_family,
                         .options = furrr_options(seed = TRUE))
})

plan(sequential)

mod_clim    <- ar1_fits$clim
mod_trait   <- ar1_fits$trait
mod_species <- ar1_fits$species

write_rds(mod_clim,    file.path(out_dir, "ar1_clim_bb.rds"))
write_rds(mod_trait,   file.path(out_dir, "ar1_trait_bb.rds"))
write_rds(mod_species, file.path(out_dir, "ar1_species_bb.rds"))

sanity(mod_clim); sanity(mod_trait); sanity(mod_species)
tidy(mod_clim, "ran_pars"); tidy(mod_trait, "ran_pars"); tidy(mod_species, "ran_pars")

# predictions on newdata should match fitted values, confirming the poly basis is reused
tibble(fitted = predict(mod_species)$est[1:200],
       newdata = predict(mod_species, newdata = dat_model |> slice(1:200))$est) |>
  summarise(max_diff = max(abs(fitted - newdata)))   # expect ~0


# COMPARISON MODELS
# null, site random intercept only, and each selected covariate set without the spatiotemporal field
fit_nonspatial <- function(formula) {
  sdmTMB(formula, data = dat_model, weights = dat_model$weights, mesh = mesh_sdmtmb,
         spatial = "off", spatiotemporal = "off", family = bb_family, reml = FALSE,
         control = sdmTMBcontrol(newton_loops = 1))
}

comparison_fits <- list(null          = fit_nonspatial(prop_pos ~ 1),
                        re_only       = fit_nonspatial(prop_pos ~ 1 + (1 | ID)),
                        clim_no_st    = fit_nonspatial(f_clim),
                        trait_no_st   = fit_nonspatial(f_trait),
                        species_no_st = fit_nonspatial(f_species))

map(comparison_fits, sanity)
write_rds(comparison_fits, file.path(out_dir, "comparison_fits_bb.rds"))


# MODEL COMPARISON
# AIC, Akaike weights and deviance explained for all eight models
aic_tab <- tibble(model = c("Null", "Random effect only", model_labels, model_labels),
                  covariates = c("None", "None", "Climate + land cover", "Climate + land cover + trait group",
                                 "Climate + land cover + species", "Climate + land cover",
                                 "Climate + land cover + trait group", "Climate + land cover + species"),
                  site_re = c("No", rep("Yes", 7)),
                  st_field = c(rep("No", 5), rep("AR1", 3)),
                  fit = c(unname(comparison_fits), list(mod_clim, mod_trait, mod_species))) |>
  mutate(k = map_dbl(fit, ~ attr(logLik(.x), "df")),
         logLik = map_dbl(fit, ~ as.numeric(logLik(.x))),
         AIC = map_dbl(fit, AIC)) |>
  select(-fit) |>
  mutate(delta_AIC = AIC - min(AIC),
         weight = exp(-delta_AIC / 2) / sum(exp(-delta_AIC / 2)),
         dev_explained = 1 - logLik / logLik[model == "Null"]) |>
  arrange(AIC)

aic_tab
write_csv(aic_tab, file.path(out_dir, "aic_table_bb.csv"))


# MESH SENSITIVITY (NOT RUN)
# the same formulas on the 500-vertex mesh; slow, so run separately if needed
# plan(multisession, workers = 3)
# ar1_fits_500 <- future_map(list(clim = f_clim, trait = f_trait, species = f_species),
#                            fit_ar1, dat = dat_model, mesh = mesh_sdmtmb_500,
#                            threads = n_threads, family = bb_family,
#                            .options = furrr_options(seed = TRUE))
# plan(sequential)
# write_rds(ar1_fits_500, file.path(out_dir, "ar1_fits_bb_500.rds"))
# map(ar1_fits_500, sanity)
# map_dbl(ar1_fits_500, AIC)


# LABELS
# readable labels for every candidate term
lag_label <- function(l) if_else(l == 0, "(Current Month)", paste0("Lag ", l, if_else(l == 1, " Month", " Months")))

clim_lookup <- c(
  prcp = "Precipitation (Current Month)", prcp_lag1 = "Precipitation Lag 1 Month",
  prcp_lag5 = "Precipitation Lag 5 Months", prcp_lag12 = "Precipitation Lag 12 Months",
  tmax = "Tmax (Current Month)", tmax_lag1 = "Tmax Lag 1 Month", tmax_lag6 = "Tmax Lag 6 Months",
  tmax_lag12 = "Tmax Lag 12 Months", tmin = "Tmin (Current Month)", tmin_lag1 = "Tmin Lag 1 Month",
  tmin_lag6 = "Tmin Lag 6 Months", tmin_lag12 = "Tmin Lag 12 Months",
  developed = "Developed Cover", forest = "Forest Cover", wetlands = "Wetland Cover"
)

common_names <- c(vireo = "Red-eyed Vireo", robin = "American Robin", phoebe = "Eastern Phoebe",
                  woodthrush = "Wood Thrush", yrwarbler = "Yellow-rumped Warbler", hermitthrush = "Hermit Thrush",
                  cardinal = "Northern Cardinal", yellowthroat = "Common Yellowthroat", wevireo = "White-eyed Vireo",
                  greenheron = "Green Heron", pinewarbler = "Pine Warbler", nightheron = "Black-crowned Night Heron")

bird_terms_tab <- species_traits |>
  inner_join(group_lags, by = "trait_group", relationship = "many-to-many") |>
  mutate(term = paste0(sp_code, "_lag", n_lag),
         label = paste(common_names[sp_code], "Detection", lag_label(n_lag)))

trait_terms_tab <- group_lags |>
  mutate(term = paste0("geo_mean_", str_replace_all(trait_group, " ", "_"), "_lag", n_lag),
         label = paste(str_to_title(trait_group), "Detection", lag_label(n_lag)))

var_lookup <- c(clim_lookup,
                setNames(trait_terms_tab$label, trait_terms_tab$term),
                setNames(bird_terms_tab$label, bird_terms_tab$term))


# FIXED-EFFECT AND RANDOM-EFFECT TABLES
fixed_effects_table <- bind_rows(
  tidy(mod_clim,    effects = "fixed", conf.int = TRUE) |> mutate(model = "Climate"),
  tidy(mod_trait,   effects = "fixed", conf.int = TRUE) |> mutate(model = "Trait group"),
  tidy(mod_species, effects = "fixed", conf.int = TRUE) |> mutate(model = "Species level")
) |>
  mutate(variable = if_else(term == "(Intercept)", "Intercept", str_extract(term, "(?<=poly\\().+?(?=,)")),
         degree = case_when(term == "(Intercept)" ~ NA_character_,
                            str_detect(term, "1$") ~ "Linear",
                            TRUE ~ "Quadratic"),
         Variable = if_else(variable == "Intercept", "Intercept", var_lookup[variable]),
         significant = conf.low > 0 | conf.high < 0) |>
  select(Model = model, Variable, `Linear / Quad` = degree, Estimate = estimate,
         `Std. Error` = std.error, `95% CI (Lower)` = conf.low, `95% CI (Upper)` = conf.high, significant)

fixed_effects_table |> filter(is.na(Variable))   # expect 0 rows

ran_pars_table <- bind_rows(
  tidy(mod_clim,    "ran_pars", conf.int = TRUE) |> mutate(model = "Climate"),
  tidy(mod_trait,   "ran_pars", conf.int = TRUE) |> mutate(model = "Trait group"),
  tidy(mod_species, "ran_pars", conf.int = TRUE) |> mutate(model = "Species level")
)

fixed_effects_table |> print(n = Inf)
ran_pars_table |> print(n = Inf)

write_csv(fixed_effects_table, file.path(out_dir, "fixed_effects_bb.csv"))
write_csv(ran_pars_table,      file.path(out_dir, "ran_pars_bb.csv"))


# RESPONSE CURVES
# predicted seroprevalence as each term varies over a given range, others at their mean;
# population-level at the mean site location and last time step, random effects excluded
inv_cloglog <- function(x) 1 - exp(-exp(x))

make_curves <- function(model, vars, model_name, probs) {
  means <- dat_model |>
    summarise(across(c(all_of(vars), X, Y), \(x) mean(x, na.rm = TRUE))) |>
    mutate(ID = NA, time_step = max(dat_model$time_step))
  map_dfr(vars, \(v) {
    nd <- means[rep(1, 100), ]
    nd[[v]] <- seq(quantile(dat_model[[v]], probs[1]), quantile(dat_model[[v]], probs[2]), length.out = 100)
    nd |> mutate(variable = v, x_value = nd[[v]])
  }) |>
    (\(nd) predict(model, newdata = nd, se_fit = TRUE, re_form = NA, re_form_iid = NA))() |>
    mutate(model = model_name)
}

build_curves <- function(probs) {
  bind_rows(
    make_curves(mod_clim,    sel_clim$terms,    "Climate",       probs),
    make_curves(mod_trait,   sel_trait$terms,   "Trait group",   probs),
    make_curves(mod_species, sel_species$terms, "Species level", probs)
  ) |>
    left_join(scaling_params, by = "variable") |>
    mutate(x_original = x_value * sd + mean,
           label = var_lookup[variable],
           fit = inv_cloglog(est),
           lwr = inv_cloglog(est - 1.96 * est_se),
           upr = inv_cloglog(est + 1.96 * est_se))
}

curves      <- build_curves(c(0.025, 0.975))
curves_full <- build_curves(c(0, 1))

curves |> group_by(model, variable) |> summarise(min_x = min(x_original), max_x = max(x_original), .groups = "drop") |> print(n = Inf)
write_rds(curves,      file.path(out_dir, "response_curves_bb.rds"))
write_rds(curves_full, file.path(out_dir, "response_curves_fullrange_bb.rds"))

# rugs of observed values: a sample within the 95% range, all distinct values for the full range
set.seed(42)
rug_dat <- dat_model |>
  select(all_of(unique(curves$variable))) |>
  pivot_longer(everything(), names_to = "variable", values_to = "x_value") |>
  inner_join(curves |> group_by(variable) |> summarise(lo = min(x_value), hi = max(x_value)), by = "variable") |>
  filter(between(x_value, lo, hi)) |>
  group_by(variable) |>
  slice_sample(n = 1000) |>
  ungroup() |>
  left_join(scaling_params, by = "variable") |>
  mutate(x_original = x_value * sd + mean)

rug_full <- dat_model |>
  select(all_of(unique(curves_full$variable))) |>
  pivot_longer(everything(), names_to = "variable", values_to = "x_value") |>
  distinct(variable, x_value = round(x_value, 2)) |>
  left_join(scaling_params, by = "variable") |>
  mutate(x_original = x_value * sd + mean)


# COEFFICIENT AND RESPONSE CURVE PLOTS
# filled point and * mark terms whose 95% CI excludes zero
model_cols <- viridis::viridis(3, option = "D", begin = 0.1, end = 0.85) |> setNames(model_labels)

sig_var <- fixed_effects_table |>
  filter(Variable != "Intercept") |>
  group_by(Model, Variable) |>
  summarise(sig = any(significant), .groups = "drop")

plot_coef <- function(model_name) {
  fixed_effects_table |>
    filter(Model == model_name, Variable != "Intercept") |>
    mutate(Variable = factor(Variable, levels = rev(unname(var_lookup)))) |>
    ggplot(aes(x = Estimate, y = Variable)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbarh(aes(xmin = `95% CI (Lower)`, xmax = `95% CI (Upper)`),
                   height = 0, color = model_cols[model_name]) +
    geom_point(aes(shape = significant), size = 2.5, color = model_cols[model_name]) +
    geom_text(data = \(d) filter(d, significant), aes(x = `95% CI (Upper)`, label = "*"),
              hjust = -0.4, size = 6, color = "black") +
    facet_wrap(~`Linear / Quad`, scales = "free_x") +
    scale_shape_manual(values = c("FALSE" = 1, "TRUE" = 16), guide = "none") +
    labs(x = "Coefficient estimate (cloglog scale)", y = NULL, title = model_name) +
    theme_bw()
}

plot_curve <- function(model_name, curve_data = curves, rug_data = rug_dat) {
  curve_dat <- curve_data |>
    filter(model == model_name) |>
    left_join(sig_var, by = c("model" = "Model", "label" = "Variable")) |>
    mutate(panel = if_else(sig, paste0(label, " *"), label),
           panel = factor(panel, levels = unique(panel)))
  rug_panel <- rug_data |>
    inner_join(curve_dat |> distinct(variable, panel), by = "variable")
  ggplot(curve_dat, aes(x = x_original)) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), fill = model_cols[model_name], alpha = 0.3) +
    geom_line(aes(y = fit), color = model_cols[model_name], linewidth = 0.7) +
    geom_rug(data = rug_panel, aes(x = x_original), inherit.aes = FALSE, alpha = 0.05, sides = "b") +
    facet_wrap(~panel, scales = "free", ncol = 3) +
    labs(x = NULL, y = "EEEV seroprevalence", title = model_name) +
    theme_bw()
}

curves |> left_join(sig_var, by = c("model" = "Model", "label" = "Variable")) |> filter(is.na(sig)) |> distinct(model, label)   # expect 0 rows

coef_clim          <- plot_coef("Climate")
coef_trait         <- plot_coef("Trait group")
coef_species       <- plot_coef("Species level")
curve_clim         <- plot_curve("Climate")
curve_trait        <- plot_curve("Trait group")
curve_species      <- plot_curve("Species level")
curve_full_clim    <- plot_curve("Climate",       curves_full, rug_full)
curve_full_trait   <- plot_curve("Trait group",   curves_full, rug_full)
curve_full_species <- plot_curve("Species level", curves_full, rug_full)

ggsave(file.path(fig_dir, "coef_climate.jpeg"),                   coef_clim,          height = 6, width = 10, units = "in", dpi = 600)
ggsave(file.path(fig_dir, "coef_trait_group.jpeg"),               coef_trait,         height = 6, width = 10, units = "in", dpi = 600)
ggsave(file.path(fig_dir, "coef_species_level.jpeg"),             coef_species,       height = 7, width = 10, units = "in", dpi = 600)
ggsave(file.path(fig_dir, "curves_climate.jpeg"),                 curve_clim,         height = 6, width = 10, units = "in", dpi = 600)
ggsave(file.path(fig_dir, "curves_trait_group.jpeg"),             curve_trait,        height = 7, width = 10, units = "in", dpi = 600)
ggsave(file.path(fig_dir, "curves_species_level.jpeg"),           curve_species,      height = 9, width = 10, units = "in", dpi = 600)
ggsave(file.path(fig_dir, "curves_climate_fullrange.jpeg"),       curve_full_clim,    height = 6, width = 10, units = "in", dpi = 600)
ggsave(file.path(fig_dir, "curves_trait_group_fullrange.jpeg"),   curve_full_trait,   height = 7, width = 10, units = "in", dpi = 600)
ggsave(file.path(fig_dir, "curves_species_level_fullrange.jpeg"), curve_full_species, height = 7, width = 10, units = "in", dpi = 600)


# RESIDUAL TEMPORAL AUTOCORRELATION
# one residual series per site, the level at which the models were fit; bird lags (3, 5) and the
# annual lag (12) are marked
set.seed(42)
resid_long <- dat_model |>
  select(ID, time_step) |>
  mutate(Climate = residuals(mod_clim, type = "mle-mvn"),
         `Trait group` = residuals(mod_trait, type = "mle-mvn"),
         `Species level` = residuals(mod_species, type = "mle-mvn")) |>
  pivot_longer(all_of(model_labels), names_to = "model", values_to = "resid")

resid_long |>
  group_by(model) |>
  summarise(n = n(), n_na = sum(is.na(resid)), n_inf = sum(is.infinite(resid)), .groups = "drop")

site_acf <- resid_long |>
  complete(model, ID, time_step = 1:96) |>
  arrange(model, ID, time_step) |>
  group_by(model, ID) |>
  reframe(lag = 1:24,
          acf = as.numeric(acf(resid, lag.max = 24, na.action = na.pass, plot = FALSE)$acf)[-1])

acf_summary <- site_acf |>
  group_by(model, lag) |>
  summarise(median_acf = median(acf, na.rm = TRUE),
            q10 = quantile(acf, 0.10, na.rm = TRUE),
            q90 = quantile(acf, 0.90, na.rm = TRUE), .groups = "drop") |>
  mutate(model = factor(model, levels = model_labels))

acf_summary |> filter(lag %in% c(1, 2, 3, 5, 12)) |> print(n = Inf)

acf_plot <- ggplot(acf_summary, aes(x = lag)) +
  geom_hline(yintercept = 0, color = "grey50") +
  geom_vline(xintercept = c(3, 5), linetype = "dashed", color = "firebrick", linewidth = 0.4) +
  geom_vline(xintercept = 12, linetype = "dotted", color = "grey30", linewidth = 0.4) +
  geom_ribbon(aes(ymin = q10, ymax = q90, fill = model), alpha = 0.25) +
  geom_line(aes(y = median_acf, color = model), linewidth = 0.7) +
  scale_color_manual(values = model_cols) +
  scale_fill_manual(values = model_cols) +
  scale_x_continuous(breaks = seq(0, 24, 3)) +
  facet_wrap(~model, ncol = 3) +
  labs(x = "Lag (months)", y = "Residual autocorrelation across sites") +
  theme_bw() +
  theme(legend.position = "none")

ggsave(file.path(fig_dir, "residual_acf.jpeg"), acf_plot, height = 4, width = 10, units = "in", dpi = 600)
write_csv(acf_summary, file.path(out_dir, "residual_acf_bb.csv"))


# PAPER TABLES
# Tables 1-7 written to a single .docx
fmt_ft <- function(ft, caption) {
  ft |>
    set_caption(caption) |>
    font(fontname = "Times New Roman", part = "all") |>
    fontsize(size = 10, part = "all") |>
    theme_booktabs() |>
    autofit()
}

vif_tab <- bind_rows(
  vif_clim$drop_log    |> mutate(Model = "Climate"),
  vif_trait$drop_log   |> mutate(Model = "Trait group"),
  vif_species$drop_log |> mutate(Model = "Species level")
) |>
  transmute(Model, Step = step, `Term removed` = var_lookup[removed], `VIF at removal` = round(vif, 1))

sel_tab <- bind_rows(
  sel_clim$sel_log    |> mutate(Model = "Climate"),
  sel_trait$sel_log   |> mutate(Model = "Trait group"),
  sel_species$sel_log |> mutate(Model = "Species level")
) |>
  transmute(Model, Step = step,
            `Term removed` = if_else(is.na(removed), "Full VIF-cleared model", var_lookup[removed]),
            AIC = round(AIC, 1), `Delta AIC` = round(delta_AIC, 2))

comp_tab <- aic_tab |>
  transmute(Model = model, Covariates = covariates, `Site random effect` = site_re,
            `Spatiotemporal field` = st_field, Parameters = k, `Log-likelihood` = round(logLik, 1),
            AIC = round(AIC, 1), `Delta AIC` = round(delta_AIC, 1),
            `Akaike weight` = if_else(weight < 0.001, "<0.001", as.character(round(weight, 3))),
            `Deviance explained (%)` = round(100 * dev_explained, 1))

coef_tab <- fixed_effects_table |>
  filter(Variable != "Intercept") |>
  mutate(cell = paste0(round(Estimate, 1), " [", round(`95% CI (Lower)`, 1), ", ",
                       round(`95% CI (Upper)`, 1), "]", if_else(significant, " *", ""))) |>
  select(Variable, Term = `Linear / Quad`, Model, cell) |>
  pivot_wider(names_from = Model, values_from = cell) |>
  mutate(across(everything(), \(x) replace_na(x, "")))

ran_tab <- ran_pars_table |>
  mutate(term = recode(term, range = "Spatial range (km)", sigma_E = "Spatiotemporal SD (sigma_E)",
                       rho = "AR1 correlation (rho)", phi = "Beta-binomial precision (phi)",
                       `sd__(Intercept)` = "Site random intercept SD"),
         cell = if_else(is.na(conf.low), as.character(round(estimate, 2)),
                        paste0(round(estimate, 2), " [", round(conf.low, 2), ", ", round(conf.high, 2), "]"))) |>
  select(Parameter = term, model, cell) |>
  pivot_wider(names_from = model, values_from = cell)

sample_tab <- dat_model |>
  group_by(year) |>
  summarise(Sites = n_distinct(ID), `Site-months` = n(), `Birds tested` = sum(weights),
            `Positive site-months` = sum(eee_pos > 0), `Positive birds` = sum(eee_pos), .groups = "drop") |>
  transmute(Year = as.character(year), Sites, `Site-months`, `Birds tested`, `Positive site-months`, `Positive birds`) |>
  bind_rows(dat_model |>
              summarise(Year = "Total", Sites = n_distinct(ID), `Site-months` = n(), `Birds tested` = sum(weights),
                        `Positive site-months` = sum(eee_pos > 0), `Positive birds` = sum(eee_pos)))

bird_status <- function(term, vif_obj, sel_obj) {
  case_when(term %in% vif_obj$drop_log$removed ~ "Removed (VIF)",
            term %in% sel_obj$sel_log$removed  ~ "Removed (AIC)",
            term %in% sel_obj$terms            ~ "Retained",
            TRUE ~ NA_character_)
}

pred_tab <- bind_rows(
  trait_terms_tab |> transmute(Model = "Trait group", `Trait group` = str_to_title(trait_group),
                               Predictor = str_to_title(trait_group), `Lag (months)` = n_lag,
                               Status = bird_status(term, vif_trait, sel_trait)),
  bird_terms_tab |> transmute(Model = "Species level", `Trait group` = str_to_title(trait_group),
                              Predictor = common_names[sp_code], `Lag (months)` = n_lag,
                              Status = bird_status(term, vif_species, sel_species))
) |>
  arrange(Model, `Trait group`, Predictor, `Lag (months)`)

ft1 <- fmt_ft(flextable(vif_tab),
              "Table 1. Variance inflation factor (VIF) screening for the three global models. Each model started from all climate and land cover terms (plus its bird terms) entered as second-order polynomials, using a beta-binomial GLMM with a complementary log-log link and a site random intercept; terms were removed one at a time, highest VIF first, until all terms had VIF < 10.")
ft2 <- fmt_ft(flextable(sel_tab),
              "Table 2. Backward AIC selection on the VIF-screened terms of each global model (beta-binomial likelihood, static spatial field, site random intercept, 253-vertex mesh, maximum likelihood). At each step the term whose removal most lowered AIC was dropped; selection stopped when no removal improved AIC.")
ft3 <- fmt_ft(flextable(comp_tab),
              "Table 3. Comparison of the three final models with a null model (intercept only), a site random-effect-only model and the same covariate sets without the spatiotemporal field. All models used a beta-binomial likelihood with a complementary log-log link and the same data, and were fit by maximum likelihood. Deviance explained was calculated as 1 - (model deviance / null deviance), where deviance = -2 x log-likelihood and the null model is the intercept-only model.")
ft4 <- fmt_ft(flextable(coef_tab),
              "Table 4. Fixed-effect estimates [95% CI] on the complementary log-log scale for the three final models. Predictors were standardized and entered as orthogonal second-order polynomials (linear and quadratic terms). Coefficient magnitudes reflect the orthogonal polynomial basis and are not directly interpretable as effect sizes; see response curves. Blank cells indicate the term was not retained in that model. * = 95% CI excludes zero.")
ft5 <- fmt_ft(flextable(ran_tab),
              "Table 5. Spatiotemporal, overdispersion and random-effect parameters [95% CI] for the three final models. Range is the distance at which spatial correlation falls to about 0.13; sigma_E is the standard deviation of the spatiotemporal field; rho is the AR1 correlation between consecutive months; phi is the beta-binomial precision (smaller values indicate stronger overdispersion). A county random intercept was omitted because its variance was estimated at zero.")
ft6 <- fmt_ft(flextable(sample_tab),
              "Table 6. Surveillance data by year: sentinel sites, site-months, birds tested (testing weeks x 6 chickens), and site-months and birds testing positive for EEEV.")
ft7 <- fmt_ft(flextable(pred_tab),
              "Table 7. Candidate bird detection predictors and their outcome in VIF screening and backward AIC selection. Detection frequency is the monthly, model-smoothed probability of detection on an eBird checklist within each site buffer; trait-group predictors are geometric means across member species. Lags were set a priori by trait group: residents 0 and 2 months, fall migrants 3 and 5 months, spring migrants 1 and 3 months. Before modelling, species were retained only if they were reported on more than 1% of checklists in at least 10% of site-months; wood thrush (4.2% of site-months) was excluded from both the species-level and trait-group predictors.")

save_as_docx(ft1, ft2, ft3, ft4, ft5, ft6, ft7, path = file.path(out_dir, "paper_tables_global_bb.docx"))
