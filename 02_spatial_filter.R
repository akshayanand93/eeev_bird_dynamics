# OBJECTIVE
# Apply 5 Km spatial buffers to the eBird data (both the species-filtered and all-species datasets) aligned with the sentinal chicken coops used for seroconversion observations

# LIBRARIES
library(arrow)
library(dplyr)
library(sf)
library(readr)


# SPECIES-FILTERED
# Convert time format to usable form
ebd$observation_date <- as.Date(ebd$observation_date)

write.table(ebd, "ebd.txt", 
            row.names = FALSE, sep = "\t", quote = FALSE)


#SPATIAL BUFFER FILTERING
# FILES
# Identify the inputs
filtered_ebd_txt_path <- "your_directory\\filename.txt"
filtered_ebd_parquet_path <- "your_directory\\filename.txt.parquet"
# file containing locations of the sites of interest
unique_sites <- "your_directory\\filename.txt"


# Create point locations with one row per site
# unique_sites.csv contains all the sentinal chicken coop locations
point_locations <- read_csv("unique_sites.csv")
point_locations<-point_locations[,2:4]
# column 2 is the site ID; column 3 is the longitude; column 4 is the latitude
buffer_radius_m <- 5000
lon_col <- "longitude"
lat_col  <- "latitude"


# CONVERT TXT → PARQUET
txt_to_parquet <- function(txt_path, out_path) {
  message("Converting TXT → Parquet …")
  
  ds <- read_csv_arrow(
    txt_path,
    parse_options   = CsvParseOptions$create(delimiter = "\t"),
    convert_options = CsvConvertOptions$create(
      null_values         = c("", "NA"),
      strings_can_be_null = TRUE,
      col_types           = schema(observer_id = utf8())
    ),
    as_data_frame = FALSE
  ) |>
    select(-observer_id)
  
  write_parquet(ds, out_path, compression = "snappy")
  message("Parquet written to: ", out_path)
  invisible(out_path)
}

if (!file.exists(filtered_ebd_parquet_path)) {
  txt_to_parquet(filtered_ebd_txt_path, filtered_ebd_parquet_path)
} else {
  message("Parquet already exists — skipping conversion: ", filtered_ebd_parquet_path)
}


# BUILD SPATIAL BUFFERS
# CRS 4326 used because coop sites' longitude/latitude coordinates are known
point_locations <- point_locations %>% filter(lon != "unknown")

sites_sf <- st_as_sf(
  point_locations,
  coords = c("lon", "lat"),
  crs    = 4326
)

# Use Albers to create circular buffers with radius of 5Km
sites_proj <- st_transform(sites_sf, crs = 5070)

buffers_proj <- st_buffer(sites_proj, dist = buffer_radius_m)

# Make bounding box
union_buffer_proj <- st_union(buffers_proj)

union_buffer_wgs84 <- st_transform(union_buffer_proj, crs = 4326)

bbox <- st_bbox(union_buffer_wgs84)
cat(sprintf(
  "Bounding box (WGS84): lon [%.4f, %.4f]  lat [%.4f, %.4f]\n",
  bbox["xmin"], bbox["xmax"], bbox["ymin"], bbox["ymax"]
))

# Conduct lazy arrow query with bounding box pre-filter
filtered_ebd_ds_parquet <- open_dataset(filtered_ebd_parquet_path, format = "parquet")

filtered_ebd_candidates <- filtered_ebd_ds_parquet |>
  mutate(
    lon = as.numeric(.data[["longitude"]]),
    lat = as.numeric(.data[["latitude"]])
  ) |>
  filter(
    lon >= !!bbox["xmin"],
    lon <= !!bbox["xmax"],
    lat >= !!bbox["ymin"],
    lat <= !!bbox["ymax"]
  ) |>
  collect()

message(sprintf("Candidate rows after bounding-box filter: %s",
                format(nrow(filtered_ebd_candidates), big.mark = ",")))


# Conduct spatial join with buffers
filtered_ebd_sf <- st_as_sf(
  filtered_ebd_candidates,
  coords = c("longitude", "latitude"),
  crs    = 4326,
  remove = FALSE   # keep original lon/lat columns
)

filtered_ebd_proj <- st_transform(filtered_ebd_sf, crs = 5070)

filtered_ebd_in_buffers <- st_join(
  filtered_ebd_proj,
  buffers_proj[, c("ID")],
  join      = st_within,
  left      = FALSE
)

filtered_ebd <- filtered_ebd_in_buffers |>
  st_drop_geometry() |>
  as_tibble()

message(sprintf("Records within buffers: %s",
                format(nrow(filtered_ebd), big.mark = ",")))


#INSPECT AND SAVE RESULTS
# Inspect results
glimpse(filtered_ebd)

filtered_ebd |>
  count(ID, sort = TRUE) |>
  print()

# Save filtered results
filtered_ebd_out_parquet <- "filtered_ebd_in_5k_buffers.parquet"
filtered_ebd_out_csv <- "filtered_ebd_in_5k_buffers.csv"

write_parquet(filtered_ebd, filtered_ebd_out_parquet)
write_csv_arrow(filtered_ebd, filtered_ebd_out_csv)


# ALL-SPECIES
# Repeat the above procedure with the all-species dataset

#FILES
# Identify the inputs
sed_tot_txt_path <- "your_directory\\filename.txt"
sed_tot_parquet_path <- "your_directory\\filename.txt.parquet"

# Point locations already created, so don't need to repeat that step
#
# CONVERT TXT -> PARQUET
sed_tot_txt_to_parquet <- function(txt_path, out_path) {
  message("Converting TXT → Parquet …")
  
  ds <- read_csv_arrow(
    txt_path,
    parse_options   = CsvParseOptions$create(delimiter = "\t"),
    convert_options = CsvConvertOptions$create(
      null_values         = c("", "NA"),
      strings_can_be_null = TRUE,
      col_types           = schema(observer_id = utf8())
    ),
    as_data_frame = FALSE
  ) |>
    select(-observer_id)
  
  write_parquet(ds, out_path, compression = "snappy")
  message("Parquet written to: ", out_path)
  invisible(out_path)
}

if (!file.exists(sed_tot_parquet_path)) {
  txt_to_parquet(sed_tot_txt_path, sed_tot_parquet_path)
} else {
  message("Parquet already exists — skipping conversion: ", sed_tot_parquet_path)
}


# Use the spatial buffers and bounding box already created
# Conduct lazy arrow query with bounding-box pre-filter
sed_tot_ds_parquet <- open_dataset(sed_tot_parquet_path, format = "parquet")

names(open_dataset(sed_tot_parquet_path))

# Coerce text columns to numeric
sed_tot_candidates <- sed_tot_ds_parquet |>
  mutate(
    lon = as.numeric(.data[["longitude"]]),
    lat = as.numeric(.data[["latitude"]])
  ) |>
  filter(
    lon >= !!bbox["xmin"],
    lon <= !!bbox["xmax"],
    lat >= !!bbox["ymin"],
    lat <= !!bbox["ymax"]
  ) |>
  collect()

message(sprintf("Candidate rows after bounding-box filter: %s",
                format(nrow(sed_tot_candidates), big.mark = ",")))


# Conduct spatial join within buffers
sed_tot_sf <- st_as_sf(
  sed_tot_candidates,
  coords = c("longitude", "latitude"),
  crs    = 4326,
  remove = FALSE
)

sed_tot_proj <- st_transform(sed_tot_sf, crs = 5070)

# st_join to add chicken coop ID from when buffers around coops were created
sed_tot_in_buffers <- st_join(
  sed_tot_proj,
  buffers_proj[, c("ID")],
  join      = st_within,
  left      = FALSE
)


sed_tot <- sed_tot_in_buffers |>
  st_drop_geometry() |>
  as_tibble()

message(sprintf("Records within buffers: %s",
                format(nrow(sed_tot), big.mark = ",")))


# INSPECT AND SAVE RESULTS
glimpse(sed_tot)

sed_tot |>
  count(ID, sort = TRUE) |>
  print()

sed_tot_out_parquet <- "sed_tot_in_5k_buffers.parquet"
sed_tot_out_csv <- "sed_tot_in_5k_buffers.csv"

write_parquet(sed_tot, sed_tot_out_parquet)
write_csv_arrow(sed_tot, sed_tot_out_csv)
