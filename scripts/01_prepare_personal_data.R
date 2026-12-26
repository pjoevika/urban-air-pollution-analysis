library(tidyverse)
library(lubridate)
library(sf)

personal_dir <- "data/personal"
annotation_path <- "data/personal_annotations_v2.csv"
output_dir <- "data/processed"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
tz_local <- "America/Toronto"

# 1. Import only the personal AirCasting exports (not train/test or processed files).
files <- list.files(personal_dir,
  pattern = "\\.csv(\\.csv)?$",
  full.names = TRUE, ignore.case = TRUE)
stopifnot(length(files) == 20L)

read_session <- function(path) {
  x <- read_csv(path, skip = 8, col_types = cols(.default = col_character()),
                show_col_types = FALSE)
  stopifnot(all(c("ObjectID", "Session_Name", "Timestamp", "Latitude", "Longitude",
                  "1:Measurement_Value", "2:Measurement_Value") %in% names(x)))
  tibble(source_file = basename(path),
         source_row = seq_len(nrow(x)),
         session_name = str_trim(x$Session_Name),
         timestamp = ymd_hms(x$Timestamp, tz = tz_local),
         latitude = as.numeric(x$Latitude), longitude = as.numeric(x$Longitude),
         PM1 = as.numeric(x$`1:Measurement_Value`),
         PM25 = as.numeric(x$`2:Measurement_Value`),
         indoors_raw = if ("Indoors" %in% names(x)) x$Indoors else NA_character_)
}
personal_raw <- map_dfr(files, read_session)
stopifnot(!anyNA(personal_raw$timestamp))

session_inventory <- personal_raw |>
  group_by(source_file) |>
  summarise(session_name = first(session_name), start_time = min(timestamp),
            end_time = max(timestamp), n_raw = n(), .groups = "drop") |>
  arrange(start_time, source_file) |>
  mutate(session_id = sprintf("S%02d", row_number()),
         elapsed_hours = as.numeric(difftime(end_time, start_time, units = "hours")))
# ID checks protect annotation matching against accidental changes in the source set.
# Private manifest replaces original hard-coded personal session names.
manifest_path <- "data/private_expected_sessions.csv"
if (!file.exists(manifest_path)) {
  stop("Restore the private session manifest before matching annotations.")
}
expected_sessions <- read_csv(manifest_path, col_types = cols(.default = col_character()),
                              show_col_types = FALSE)
stopifnot(all(c("session_id", "session_name") %in% names(expected_sessions)),
          nrow(expected_sessions) > 0, !anyDuplicated(expected_sessions$session_id),
          all(expected_sessions$session_id %in% session_inventory$session_id))
actual_names <- session_inventory$session_name[
  match(expected_sessions$session_id, session_inventory$session_id)]
stopifnot(identical(expected_sessions$session_name, actual_names))

personal_raw <- personal_raw |>
  left_join(select(session_inventory, source_file, session_id), by = "source_file") |>
  mutate(date = as.Date(timestamp, tz = tz_local),
         sampling_period = month(timestamp, label = TRUE, abbr = FALSE),
         gps_valid = is.finite(latitude) & is.finite(longitude) &
           between(latitude, -90, 90) & between(longitude, -180, 180),
         indoor_export = case_when(indoors_raw == "1" ~ "Indoor",
                                   indoors_raw == "0" ~ "Outdoor", TRUE ~ NA_character_)) |>
  arrange(session_id, timestamp, source_row)

# 2. Audit and clean PM2.5. Keep rows with invalid GPS for temporal analysis if any.
data_audit <- personal_raw |>
  group_by(session_id, session_name) |>
  summarise(n_raw = n(), missing_PM25 = sum(is.na(PM25)),
            negative_PM25 = sum(PM25 < 0, na.rm = TRUE),
            nonfinite_PM25 = sum(!is.na(PM25) & !is.finite(PM25)),
            invalid_GPS = sum(!gps_valid), repeated_timestamps = sum(duplicated(timestamp)),
            export_labeled = sum(!is.na(indoor_export)), .groups = "drop")
personal_clean <- personal_raw |> filter(is.finite(PM25), PM25 >= 0)
# Do not silently average or discard valid duplicate timestamps if new files differ.
stopifnot(nrow(personal_clean) == nrow(distinct(personal_clean, session_id, timestamp)))

# 3. Calculate conservative time weights for observed intervals only.
# No extrapolation beyond the final timestamp; cap gaps at the nominal interval.
personal_clean <- personal_clean |>
  group_by(session_id) |>
  arrange(timestamp, .by_group = TRUE) |>
  mutate(next_gap_sec = as.numeric(difftime(lead(timestamp), timestamp, units = "secs")),
         nominal_interval_sec = median(next_gap_sec[next_gap_sec > 0], na.rm = TRUE),
         gap_flag = !is.na(next_gap_sec) & next_gap_sec > nominal_interval_sec,
         duration_sec = if_else(is.na(next_gap_sec), 0,
                                pmin(next_gap_sec, nominal_interval_sec)),
         high_PM25_review = PM25 >= 100) |>
  ungroup()

# 4. Join a non-overlapping field annotation table, using [start, end).
annotations <- read_csv(annotation_path, col_types = cols(.default = col_character()),
                        show_col_types = FALSE) |>
  mutate(start_time = ymd_hms(start_time, tz = tz_local),
         end_time = ymd_hms(end_time, tz = tz_local)) |>
  arrange(session_id, start_time)
stopifnot(all(annotations$session_id %in% session_inventory$session_id),
          all(annotations$start_time < annotations$end_time))
annotation_check <- annotations |> group_by(session_id) |>
  mutate(overlap = coalesce(start_time < lag(end_time), FALSE)) |> ungroup()
stopifnot(!any(annotation_check$overlap))

personal <- personal_clean |>
  left_join(annotations,
    join_by(session_id, timestamp >= start_time, timestamp < end_time),
    relationship = "many-to-one") |>
  mutate(label_conflict = !is.na(annotated_indoor_outdoor) &
           annotated_indoor_outdoor != "Unknown" & !is.na(indoor_export) &
           annotated_indoor_outdoor != indoor_export,
         # Primary labels are contextual; unresolved or conflicting rows stay Unknown.
         indoor_outdoor = case_when(label_conflict ~ "Unknown",
                                     !is.na(annotated_indoor_outdoor) ~ annotated_indoor_outdoor,
                                     TRUE ~ "Unknown"),
         # Provisional alternative for later review (not the primary grouping).
         indoor_outdoor_provisional = case_when(label_conflict ~ "Unknown",
                 !is.na(annotated_indoor_outdoor) ~ annotated_indoor_outdoor,
                 TRUE ~ coalesce(indoor_export, "Unknown")),
         annotation_confidence = coalesce(annotation_confidence,
                 if_else(is.na(indoor_export), "Unknown", "Export only - review")),
         microenvironment = coalesce(microenvironment, "Unknown"),
         sub_environment = coalesce(sub_environment, "Unknown"),
         activity = coalesce(activity, "Unknown"))
stopifnot(nrow(personal) == nrow(personal_clean))

# 5. Spatial object, not yet screened for unreliable indoor/underground GPS.
personal_sf <- personal |> filter(gps_valid) |>
  st_as_sf(coords = c("longitude", "latitude"), crs = 4326, remove = FALSE) |>
  st_transform(26917)

# 6. Review outputs before analysis.
session_summary <- personal |>
  group_by(session_id, session_name) |>
  summarise(n = n(), interval_sec = first(nominal_interval_sec),
            elapsed_hours = as.numeric(difftime(max(timestamp), min(timestamp), units = "hours")),
            represented_hours = sum(duration_sec)/3600,
            mean_PM25 = mean(PM25), median_PM25 = median(PM25),
            weighted_mean_PM25 = if (sum(duration_sec) > 0) weighted.mean(PM25, duration_sec) else NA_real_,
            max_PM25 = max(PM25), n_gaps = sum(gap_flag), .groups = "drop")
annotation_audit <- personal |>
  group_by(session_id, indoor_outdoor, annotation_confidence) |>
  summarise(n = n(), represented_minutes = sum(duration_sec)/60, .groups = "drop")

print(data_audit, n = Inf)
print(session_summary, n = Inf)
print(annotation_audit, n = Inf)
print(count(personal, indoor_outdoor, label_conflict))

# RDS preserves time zones and sf attributes; CSV uses explicit local clock strings.
saveRDS(personal, file.path(output_dir, "personal_clean.rds"))
saveRDS(personal_sf, file.path(output_dir, "personal_spatial.rds"))
write_csv(personal |> mutate(across(c(timestamp, start_time, end_time),
             ~ format(.x, tz = tz_local, format = "%Y-%m-%d %H:%M:%S"))),
          file.path(output_dir, "personal_clean.csv"))
write_csv(data_audit, file.path(output_dir, "personal_data_audit.csv"))
write_csv(session_summary, file.path(output_dir, "personal_session_summary.csv"))
write_csv(annotation_audit, file.path(output_dir, "personal_annotation_audit.csv"))
