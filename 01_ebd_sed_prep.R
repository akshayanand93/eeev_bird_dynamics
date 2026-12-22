# OBJECTIVE
# filter the data provided by eBird to fit the hyspotheses being tested, while reducing possible errors associated with the semistructured format of eBird data

# LIBRARIES
library(auk)
library(dplyr)
library(readr)
# FILES
# Indicate input and output files for both the eBird data and sampling data
sed_file <- "your_directory\\filename.txt"
ebd_file <- "your_directory\\filename.txt"

output_sed <- "ebd_filtered_sampling.txt"
output_ebd <- "ebd_filtered.txt"


# Data filtered by species (12 relevant hosts chosen based on existing literature), distance traveled, and checklist duration
# Only complete checklists are included
# Data was limited to FL area before downloading, so location filters (e.g. auk_state, auk_county) are not included
ebird_data <- auk_ebd(ebd_file, file_sampling = sed_file) |>
  auk_species(species = c("American Robin",
                          "Eastern Phoebe",
                          "Hermit Thrush",
                          "Red-eyed Vireo",
                          "Wood Thrush",
                          "Yellow-rumped Warbler",
                          "Northern Cardinal",
                          "Common Yellowthroat",
                          "White-eyed Vireo",
                          "Green Heron",
                          "Pine Warbler",
                          "Black-crowned Night Heron")) |>
  auk_distance(distance = c(0, 5)) |>
  auk_duration(duration = c(0, 300)) |>
  auk_complete() |>
  
  auk_filter(file = output_ebd, file_sampling = output_sed, overwrite = TRUE)


#reading text file into r data frame
ebd <- read_ebd(output_ebd)
sed <- read_sampling(output_sed)

# Remove parties with greater than 10 observers
sed <- sed |>
  filter(number_observers <=10)
ebd <- ebd |>
  filter(checklist_id%in%sed$checklist_id)

write.table(ebd, "ebird_filtered_dataset.txt", 
            row.names = FALSE, sep = "\t", quote = FALSE)


# Create new outputs for the filtered, all-species sampling data file
output_sed_tot <- "ebd_filtered_sampling_tot.txt"
output_ebd_tot <- "ebd_filtered_tot.txt"

# Apply the same filters as above, including the party size, but exclude the species filter
# this will eventually be used as the denominator value for detection frequency calculations
ebird_data_tot <- auk_ebd(ebd_file, file_sampling = sed_file) |>
  auk_distance(distance = c(0, 5)) |>
  auk_duration(duration = c(0, 300)) |>
  auk_complete() |>
  
  auk_filter(file = output_ebd_tot, file_sampling = output_sed_tot, overwrite = TRUE)

#similarly filter for maximum number of observers in the party
sed_tot <- read_sampling(output_sed_tot)

sed_tot <- sed_tot |>
  filter(number_observers <= 10)

write.table(sed_tot, "sed_total.txt", 
            row.names = FALSE, sep = "\t", quote = FALSE)
