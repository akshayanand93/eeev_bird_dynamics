# Seasonal Bird Dynamics Predict Zoonotic Arbovirus Activity

Code for a study linking bias-corrected eBird detection frequency of candidate avian hosts to eastern equine encephalitis virus (EEEV) seroconversion in Florida sentinel chicken coops, 2012–2019. The analysis extends the spatiotemporal framework of Akshay et al. (2026, *Scientific Reports*), which describes the sentinel surveillance data and environmental covariates in full.

Three global models are compared: climate and land cover alone, with trait-group bird detection added, and with species-level bird detection added.

## Scripts

| Script | Purpose |
|---|---|
| `01_ebd_sed_prep.R` | eBird filtering with `auk` |
| `02_spatial_filter.R` | 5 km buffers around sentinel coops |
| `03_site_time_summarize.R` | summarise by site and month |
| `04_checklist_summaries.R` | detections and checklist totals |
| `05_detection_calc.R` | raw detection frequency |
| `06_det_compilation.R` | compile species with trait groups |
| `07_detection_frequency_gam.R` | bias-corrected detection frequency (binomial GAM per species) |
| `08_models.R` | lagged bird predictors, variable reduction, model selection, final AR1 fits, tables and figures |

Scripts `01`–`06` were written by Cassidy Martin. They expect local paths to be filled in where `"your_directory\\filename.txt"` appears.

Run in numerical order. Each script runs top to bottom and writes to `output/` and `figures/`, which are created on first run and are not tracked here.

## Data

Not included in this repository. Scripts `07` and `08` expect the following in `data/`:

- `unique_sites.csv` — sentinel coop locations (`ID`, `lon`, `lat`)
- `total_checklist_summary_by_site_time.csv` and `filtered_checklist_summary_by_site_time.csv` — outputs of script `04`
- `eeev_env_covs_filter.rds` — sentinel seroconversion with climate and land-cover covariates (Akshay et al. 2026)
- `fl_poly_trim.rds` — Florida study-area polygon

Raw eBird data must be requested from [ebird.org/data/download](https://ebird.org/data/download). Sentinel chicken surveillance data are held by the Florida Department of Health.

## Software

R 4.4 or later, with `tidyverse`, `sf`, `mgcv`, `data.table`, `fmesher`, `sdmTMB`, `glmmTMB`, `performance`, `future`, `furrr`, `parallelly`, `flextable`, `viridis`, `auk`, `arrow` and `lubridate`.

Model selection and final fitting run in parallel through `future`. Script `08` uses 11 workers for selection and 3 for the final fits; adjust `plan(multisession, workers = ...)` to suit the machine.

## Notes

- Trait-group geometric means are computed in script `08`, after the species screen, so both bird models use the same species set.
- The 500-vertex mesh sensitivity analysis is a commented block in script `08`. It is slow and is not needed for the main results.
- `sanity()` checks and the selection convergence check print during the run and should be inspected before interpreting results.
