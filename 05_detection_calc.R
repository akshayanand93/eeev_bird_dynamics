# OBJECTIVE
# Estimate detection probability for each species of interest per buffer per time
# species ebd dataset is the numerator; sed_tot dataset is denominator

# LIBRARIES
library(arrow)
# FILES
tot_checklist_summary <- "your_directory\\filename.txt"
# also read in all species' individual checklist summaries

#amro
amro_det_freq <- amro_checklist_summary |>
  left_join(
    tot_checklist_summary,
    by = c("ID", "year_month")
  ) |>
  mutate(
    det_freq = detections/tot_n_checklists
  )
write_csv_arrow(amro_det_freq, "amro_detection_frequency.csv")

#eaph
eaph_det_freq <- eaph_checklist_summary |>
  left_join(
    tot_checklist_summary,
    by = c("ID", "year_month")
  ) |>
  mutate(
    det_freq = detections/tot_n_checklists
  )
write_csv_arrow(eaph_det_freq, "eaph_detection_frequency.csv")

#heth
heth_det_freq <- heth_checklist_summary |>
  left_join(
    tot_checklist_summary,
    by = c("ID", "year_month")
  ) |>
  mutate(
    det_freq = detections/tot_n_checklists
  )
write_csv_arrow(heth_det_freq, "heth_detection_frequency.csv")

#revi
revi_det_freq <- revi_checklist_summary |>
  left_join(
    tot_checklist_summary,
    by = c("ID", "year_month")
  ) |>
  mutate(
    det_freq = detections/tot_n_checklists
  )
write_csv_arrow(revi_det_freq, "revi_detection_frequency.csv")

#woth
woth_det_freq <- woth_checklist_summary |>
  left_join(
    tot_checklist_summary,
    by = c("ID", "year_month")
  ) |>
  mutate(
    det_freq = detections/tot_n_checklists
  )
write_csv_arrow(woth_det_freq, "woth_detection_frequency.csv")

#yrwa
yrwa_det_freq <- yrwa_checklist_summary |>
  left_join(
    tot_checklist_summary,
    by = c("ID", "year_month")
  ) |>
  mutate(
    det_freq = detections/tot_n_checklists
  )
write_csv_arrow(yrwa_det_freq, "yrwa_detection_frequency.csv")

#noca
noca_det_freq <- noca_checklist_summary |>
  left_join(
    tot_checklist_summary,
    by = c("ID", "year_month")
  ) |>
  mutate(
    det_freq = detections/tot_n_checklists
  )
write_csv_arrow(noca_det_freq, "noca_detection_frequency.csv")

#coye
coye_det_freq <- coye_checklist_summary |>
  left_join(
    tot_checklist_summary,
    by = c("ID", "year_month")
  ) |>
  mutate(
    det_freq = detections/tot_n_checklists
  )
write_csv_arrow(coye_det_freq, "coye_detection_frequency.csv")

#wevi
wevi_det_freq <- wevi_checklist_summary |>
  left_join(
    tot_checklist_summary,
    by = c("ID", "year_month")
  ) |>
  mutate(
    det_freq = detections/tot_n_checklists
  )
write_csv_arrow(wevi_det_freq, "wevi_detection_frequency.csv")

#grhe
grhe_det_freq <- grhe_checklist_summary |>
  left_join(
    tot_checklist_summary,
    by = c("ID", "year_month")
  ) |>
  mutate(
    det_freq = detections/tot_n_checklists
  )
write_csv_arrow(grhe_det_freq, "grhe_detection_frequency.csv")

#piwa
piwa_det_freq <- piwa_checklist_summary |>
  left_join(
    tot_checklist_summary,
    by = c("ID", "year_month")
  ) |>
  mutate(
    det_freq = detections/tot_n_checklists
  )
write_csv_arrow(piwa_det_freq, "piwa_detection_frequency.csv")

#bcnh
bcnh_det_freq <- bcnh_checklist_summary |>
  left_join(
    tot_checklist_summary,
    by = c("ID", "year_month")
  ) |>
  mutate(
    det_freq = detections/tot_n_checklists
  )
write_csv_arrow(bcnh_det_freq, "bcnh_detection_frequency.csv")
