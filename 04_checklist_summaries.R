#OBJECTIVE
# Get checklist summaries of the ebd and sed by site and time
# Will go towards detection frequency calculations for each species

# LIBRARIES
library(dplyr)
library(arrow)
# FILES
filtered_ebd <- "your_directory\\filename.txt"
sed_tot <- "your_directory\\filename.txt"

# SPECIES-FILTERED EBD
filtered_checklist_summary <- filtered_ebd |>
  group_by(ID, year_month, scientific_name) |>
  summarise(
    n_detections = n_distinct(sampling_event_identifier),
    .groups = "drop"
  )
View(filtered_checklist_summary)
write_csv_arrow(filtered_checklist_summary, "filtered_checklist_summary_by_site_time.csv")

# Make a separate checklist for each individual species
# Shortened name for each species combines the first two letters of the first and last words in the common name
#
#american robin
amro_checklist_summary <- filtered_ebd |>
  filter(scientific_name == "Turdus migratorius") |>
  group_by(ID, year_month, scientific_name) |>
  summarise(
    detections = n_distinct(sampling_event_identifier),
    .groups = "drop"
  )
write_csv_arrow(amro_checklist_summary, "amro_checklist_summary_by_site_time.csv")

#eastern phoebe
eaph_checklist_summary <- filtered_ebd |>
  filter(scientific_name == "Sayornis phoebe") |>
  group_by(ID, year_month, scientific_name) |>
  summarise(
    detections = n_distinct(sampling_event_identifier),
    .groups = "drop"
  )
write_csv_arrow(eaph_checklist_summary, "eaph_checklist_summary_by_site_time.csv")

#hermit thrush
heth_checklist_summary <- filtered_ebd |>
  filter(scientific_name == "Catharus guttatus") |>
  group_by(ID, year_month, scientific_name) |>
  summarise(
    detections = n_distinct(sampling_event_identifier),
    .groups = "drop"
  )
write_csv_arrow(heth_checklist_summary, "heth_checklist_summary_by_site_time.csv")

#red-eyed vireo
revi_checklist_summary <- filtered_ebd |>
  filter(scientific_name == "Vireo olivaceus") |>
  group_by(ID, year_month, scientific_name) |>
  summarise(
    detections = n_distinct(sampling_event_identifier),
    .groups = "drop"
  )
write_csv_arrow(revi_checklist_summary, "revi_checklist_summary_by_site_time.csv")

#wood thrush
woth_checklist_summary <- filtered_ebd |>
  filter(scientific_name == "Hylocichla mustelina") |>
  group_by(ID, year_month, scientific_name) |>
  summarise(
    detections = n_distinct(sampling_event_identifier),
    .groups = "drop"
  )
write_csv_arrow(woth_checklist_summary, "woth_checklist_summary_by_site_time.csv")

#yellow-rumped warbler
yrwa_checklist_summary <- filtered_ebd |>
  filter(scientific_name == "Setophaga coronata") |>
  group_by(ID, year_month, scientific_name) |>
  summarise(
    detections = n_distinct(sampling_event_identifier),
    .groups = "drop"
  )
write_csv_arrow(yrwa_checklist_summary, "yrwa_checklist_summary_by_site_time.csv")

#northern cardinal
noca_checklist_summary <- filtered_ebd |>
  filter(scientific_name == "Cardinalis cardinalis") |>
  group_by(ID, year_month, scientific_name) |>
  summarise(
    detections = n_distinct(sampling_event_identifier),
    .groups = "drop"
  )
write_csv_arrow(noca_checklist_summary, "noca_checklist_summary_by_site_time.csv")

#common yellowthroat
coye_checklist_summary <- filtered_ebd |>
  filter(scientific_name == "Geothlypis trichas") |>
  group_by(ID, year_month, scientific_name) |>
  summarise(
    detections = n_distinct(sampling_event_identifier),
    .groups = "drop"
  )
write_csv_arrow(coye_checklist_summary, "coye_checklist_summary_by_site_time.csv")

#white-eyed vireo
wevi_checklist_summary <- filtered_ebd |>
  filter(scientific_name == "Vireo griseus") |>
  group_by(ID, year_month, scientific_name) |>
  summarise(
    detections = n_distinct(sampling_event_identifier),
    .groups = "drop"
  )
write_csv_arrow(wevi_checklist_summary, "wevi_checklist_summary_by_site_time.csv")

#green heron
grhe_checklist_summary <- filtered_ebd |>
  filter(scientific_name == "Butorides virescens") |>
  group_by(ID, year_month, scientific_name) |>
  summarise(
    detections = n_distinct(sampling_event_identifier),
    .groups = "drop"
  )
write_csv_arrow(grhe_checklist_summary, "grhe_checklist_summary_by_site_time.csv")

#pine warbler
piwa_checklist_summary <- filtered_ebd |>
  filter(scientific_name == "Setophaga pinus") |>
  group_by(ID, year_month, scientific_name) |>
  summarise(
    detections = n_distinct(sampling_event_identifier),
    .groups = "drop"
  )
write_csv_arrow(piwa_checklist_summary, "piwa_checklist_summary_by_site_time.csv")

#black-crowned night heron
bcnh_checklist_summary <- filtered_ebd |>
  filter(scientific_name == "Nycticorax nycticorax") |>
  group_by(ID, year_month, scientific_name) |>
  summarise(
    detections = n_distinct(sampling_event_identifier),
    .groups = "drop"
  )
write_csv_arrow(bcnh_checklist_summary, "bcnh_checklist_summary_by_site_time.csv")


# ALL-SPECIES SED
# Get the number of checklists per buffer per time for all-species (sed_tot)
# Will be used as denominator in detection frequency calculations
tot_checklist_summary <- sed_tot |>
  group_by(ID, year_month) |>
  summarise(
    tot_n_checklists = n_distinct(sampling_event_identifier),
    .groups = "drop"
  )
write_csv_arrow(tot_checklist_summary, "total_checklist_summary_by_site_time.csv")
