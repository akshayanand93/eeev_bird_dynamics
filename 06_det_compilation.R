# OBJECTIVE
# Compile all the dectection frequency data into a single table that also includes a column to display the trait group (resident, fall migrant, spring migrant) of each species

# LIBRARIES
library(tidyr)
library(dplyr)
# FILES
tot_checklist_summary <- "your_directory\\filename.txt"
# also read in all species' individual detection frequencies


# Combine all the individual species' detection frquency data
all_det_freq <- bind_rows(amro_det_freq, eaph_det_freq, heth_det_freq, revi_det_freq, woth_det_freq, yrwa_det_freq, noca_det_freq, coye_det_freq, wevi_det_freq, grhe_det_freq, piwa_det_freq, bcnh_det_freq)


# Create separate data frame with 2 columns: species name and trait group
# Should have 12 rows, one for each species of interest
sp_traits <- data.frame(
  scientific_name = c("Turdus migratorius", "Sayornis phoebe", "Catharus guttatus", "Vireo olivaceus", "Hylocichla mustelina", "Setophaga coronata", "Cardinalis cardinalis", "Geothlypis trichas", "Vireo griseus", "Butorides virescens", "Setophaga pinus", "Nycticorax nycticorax"),
  trait_group = c("fall migrant", "fall migrant", "fall migrant", "spring migrant", "fall migrant", "fall migrant", "resident", "resident", "resident", "resident", "resident", "resident")
)


# Join back to total SED to get 0% detections
# This gets every combo of site, month, and sp where a checklist exists regardless of whether or not one of the target species was recorded
all_checklist_combos <- tot_checklist_summary |>
  select(ID, year_month, tot_n_checklists) |>
  tidyr::crossing(scientific_name = ebird_species)

# Join to detection data from above
all_det_freq <- all_checklist_combos |>
  left_join(
    all_det_freq |>
      select(ID, year_month, scientific_name, det_freq),
    by = c("ID", "year_month", "scientific_name")
  ) |>
  mutate(
    det_freq = replace_na(det_freq, 0)
  )


# Left join data frame from previous step to trait group table from above
# Want all trait groups listed, even when there is no detection 
all_det_freq_w_traits <- left_join(all_det_freq, sp_traits, by = "scientific_name")

write_csv_arrow(all_det_freq_w_traits, "all_detection_frequencies_with_traits.csv")
