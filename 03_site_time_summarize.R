# OBJECTIVE
# Summarize the two data sets by site and time

# LIBRARIES
library(arrow)
library(dplyr)
# To get date in the proper format
library(lubridate)
# FILES
# spatially filtered eBird dataset limited to checklists containing species of interest
filtered_ebd <- "your_directory\\filename.txt"
# spatially filtered eBird SED for all chcklists
sed_tot <- "your_directory\\filename.txt"


# SPECIES-FILTERED
filtered_ebd <- filtered_ebd |>
  mutate(
    year = year(observation_date),
    month = month(observation_date),
    year_month = floor_date(observation_date, "month")
  )


# GROUP AND SUMMARIZE
ebird_species <- c(
  "Turdus migratorius",
  "Sayornis phoebe",
  "Catharus guttatus",
  "Vireo olivaceus",
  "Hylocichla mustelina",
  "Setophaga coronata",
  "Cardinalis cardinalis",
  "Geothlypis trichas",
  "Vireo griseus",
  "Butorides virescens",
  "Setophaga pinus",
  "Nycticorax nycticorax"
)

filtered_species_summary <- filtered_ebd |>
  filter(scientific_name %in% ebird_species) |>
  group_by(scientific_name, ID, year_month) |>
  summarise(
    n_records = n(),
    .groups = "drop"
  )

# Save results
write_csv_arrow(filtered_species_summary, "filtered_species_summary_by_site_time.csv")


# ALL-SPECIES
sed_tot <- sed_tot |>
  mutate(
    year = year(observation_date),
    month = month(observation_date),
    year_month = floor_date(observation_date, "month")
  )

# Save results
write_csv_arrow(sed_tot, "SED_total_summary")
