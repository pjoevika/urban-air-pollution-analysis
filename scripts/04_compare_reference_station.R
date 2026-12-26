library(tidyverse)
library(lubridate)

personal <- readRDS("data/processed/personal_clean.rds")
cache_dir <- "data/reference_station"
output_dir <- "outputs"
figure_dir <- "figures"
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# Get sampling dates plus the neighbouring dates to cover local/UTC boundaries.
sampling_dates <- unique(as.Date(personal$timestamp, tz = "America/Toronto"))
dates <- format(sort(unique(c(sampling_dates - 1, sampling_dates,
                              sampling_dates + 1))), "%Y-%m-%d")

get_station_day <- function(day) {
  y <- substr(day, 1, 4)
  m <- substr(day, 6, 7)
  compact <- gsub("-", "", day)
  url <- paste0("https://openaq-data-archive.s3.amazonaws.com/",
                "records/csv.gz/locationid=7570/year=", y, "/month=", m,
                "/location-7570-", compact, ".csv.gz")
  path <- file.path(cache_dir, paste0("location-7570-", compact, ".csv.gz"))
  tryCatch({
    if (!file.exists(path)) {
      tmp <- tempfile(fileext = ".csv.gz")
      on.exit(unlink(tmp), add = TRUE)
      status <- download.file(url, tmp, mode = "wb", quiet = TRUE)
      if (status != 0L || !file.exists(tmp)) stop("Download failed")
      x <- read_csv(tmp, show_col_types = FALSE, col_types = cols(
        datetime = col_datetime(), value = col_double(), .default = col_guess()))
      if (!all(c("location_id", "sensors_id", "location", "datetime", "parameter",
                 "units", "value", "lat", "lon") %in% names(x))) stop("Unexpected columns")
      if (!file.copy(tmp, path, overwrite = FALSE)) stop("Could not cache file")
    } else {
      x <- read_csv(path, show_col_types = FALSE, col_types = cols(
        datetime = col_datetime(), value = col_double(), .default = col_guess()))
    }
    list(data = x, status = "available", date = day, url = url)
  }, error = function(e) {
    message("Unavailable: ", day, " (", conditionMessage(e), ")")
    list(data = tibble(), status = conditionMessage(e), date = day, url = url)
  })
}

downloads <- map(dates, get_station_day)
reference_download_audit <- map_dfr(downloads, function(x) {
  tibble(date = x$date, status = x$status, n_records = nrow(x$data), url = x$url)
})
write_csv(reference_download_audit,
          file.path(output_dir, "reference_download_audit.csv"))
station_raw <- map_dfr(downloads, "data")
if (nrow(station_raw) == 0) stop("No reference station data downloaded.")

station_audit <- station_raw |>
  filter(parameter == "pm25") |>
  group_by(location_id, sensors_id, location, lat, lon, units) |>
  summarise(first_timestamp = min(datetime, na.rm = TRUE),
            last_timestamp = max(datetime, na.rm = TRUE),
            n = n(), n_missing = sum(!is.finite(value)),
            n_negative = sum(is.finite(value) & value < 0),
            .groups = "drop")
print(station_audit, n = Inf, width = Inf)
write_csv(station_audit, file.path(output_dir, "reference_station_metadata.csv"))

# Check concentration units rather than silently combining different units.
stopifnot(nrow(station_audit) > 0,
          all(station_audit$units %in% c("µg/m³", "μg/m³", "ug/m3", "µg/m3")))

station_pm25 <- station_raw |>
  filter(parameter == "pm25", !is.na(datetime), is.finite(value), value >= 0) |>
  transmute(hour_end = with_tz(datetime, "UTC"), station_PM25 = value) |>
  distinct() |>
  arrange(hour_end)
stopifnot(nrow(station_pm25) > 0)
if (anyDuplicated(station_pm25$hour_end)) {
  print(station_pm25 |> count(hour_end) |> filter(n > 1), n = Inf)
  stop("Reference data have conflicting measurements for the same hour; inspect sensor metadata.")
}
if (any(station_pm25$hour_end != floor_date(station_pm25$hour_end, "hour"))) {
  stop("Reference timestamps are not aligned to whole hours.")
}
write_csv(station_pm25, file.path("data/processed", "reference_station_hourly.csv"))

# Align in UTC. A reference timestamp H marks the preceding hour [H - 1 hour, H).
# Split represented intervals that cross an hourly boundary rather than attributing
# their full duration to the hour containing the measurement timestamp.
personal_intervals <- personal |>
  filter(is.finite(duration_sec), duration_sec > 0) |>
  transmute(session_id, session_name, indoor_outdoor, PM25,
            timestamp_utc = with_tz(timestamp, "UTC"),
            duration_sec,
            hour_end = floor_date(timestamp_utc, "hour") + hours(1),
            first_sec = pmin(duration_sec, as.numeric(
              difftime(hour_end, timestamp_utc, units = "secs"))),
            remaining_sec = duration_sec - first_sec)
stopifnot(all(personal_intervals$first_sec >= 0),
          all(personal_intervals$remaining_sec >= 0),
          all(personal_intervals$remaining_sec < 3600))
hourly_chunks <- bind_rows(
  personal_intervals |>
    transmute(session_id, session_name, indoor_outdoor, PM25,
              hour_end, seconds = first_sec),
  personal_intervals |>
    filter(remaining_sec > 0) |>
    transmute(session_id, session_name, indoor_outdoor, PM25,
              hour_end = hour_end + hours(1), seconds = remaining_sec)
) |>
  filter(seconds > 0)
stopifnot(isTRUE(all.equal(sum(hourly_chunks$seconds), sum(personal$duration_sec))))

# Aggregate only the observed portion of each hour; do not extrapolate to a full hour.
paired_hourly <- hourly_chunks |>
  group_by(session_id, session_name, hour_end) |>
  summarise(monitored_seconds = sum(seconds),
            personal_PM25 = weighted.mean(PM25, seconds),
            .groups = "drop") |>
  left_join(station_pm25, by = "hour_end", relationship = "many-to-one") |>
  mutate(difference = personal_PM25 - station_PM25,
         hour_end_local = with_tz(hour_end, "America/Toronto"))

reference_match_coverage <- paired_hourly |>
  summarise(session_hour_records = n(),
            matched_session_hours = sum(!is.na(station_PM25)),
            total_monitoring_hours = sum(monitored_seconds) / 3600,
            matched_monitoring_hours = sum(monitored_seconds[!is.na(station_PM25)]) / 3600,
            percent_matched = 100 * matched_monitoring_hours / total_monitoring_hours)

matched <- paired_hourly |> filter(!is.na(station_PM25))
if (nrow(matched) == 0) stop("No matching reference hours.")

reference_comparison_summary <- matched |>
  summarise(n_session_hours = n(),
            n_distinct_reference_hours = n_distinct(hour_end),
            matched_monitoring_hours = sum(monitored_seconds) / 3600,
            personal_mean = weighted.mean(personal_PM25, monitored_seconds),
            reference_mean = weighted.mean(station_PM25, monitored_seconds),
            mean_difference = weighted.mean(difference, monitored_seconds),
            ratio_of_means = if_else(reference_mean > 0,
                                     personal_mean / reference_mean, NA_real_))

reference_environment_summary <- hourly_chunks |>
  left_join(station_pm25, by = "hour_end", relationship = "many-to-one") |>
  filter(!is.na(station_PM25)) |>
  group_by(indoor_outdoor) |>
  summarise(n_sessions = n_distinct(session_id),
            matched_monitoring_hours = sum(seconds) / 3600,
            personal_mean = weighted.mean(PM25, seconds),
            reference_mean = weighted.mean(station_PM25, seconds),
            mean_difference = weighted.mean(PM25 - station_PM25, seconds),
            .groups = "drop")

reference_session_summary <- matched |>
  group_by(session_id, session_name) |>
  summarise(matched_minutes = sum(monitored_seconds) / 60,
            personal_mean = weighted.mean(personal_PM25, monitored_seconds),
            reference_mean = weighted.mean(station_PM25, monitored_seconds),
            mean_difference = weighted.mean(difference, monitored_seconds),
            .groups = "drop") |>
  arrange(session_id)

print(reference_match_coverage, width = Inf)
print(reference_comparison_summary, width = Inf)
print(reference_environment_summary, n = Inf, width = Inf)
print(reference_session_summary, n = Inf, width = Inf)

write_csv(paired_hourly, file.path(output_dir, "reference_paired_session_hours.csv"))
write_csv(reference_comparison_summary,
          file.path(output_dir, "reference_comparison_summary.csv"))
write_csv(reference_environment_summary,
          file.path(output_dir, "reference_environment_summary.csv"))
write_csv(reference_session_summary,
          file.path(output_dir, "reference_session_summary.csv"))
write_csv(reference_match_coverage,
          file.path(output_dir, "reference_match_coverage.csv"))

# Compare matched personal and fixed-site concentrations separately by recording session.
p_reference <- ggplot(reference_session_summary,
                      aes(y = factor(session_id, levels = rev(sort(unique(session_id)))))) +
  geom_segment(aes(x = reference_mean, xend = personal_mean,
                   yend = factor(session_id, levels = rev(sort(unique(session_id))))),
               linewidth = 0.7, colour = "#C2C5C8") +
  geom_point(aes(x = reference_mean, colour = "Fixed-site reference"), size = 2.7) +
  geom_point(aes(x = personal_mean, colour = "Personal monitoring"), size = 2.7) +
  scale_colour_manual(values = c("Fixed-site reference" = "#D78B35",
                                "Personal monitoring" = "#187D82")) +
  labs(x = expression("Time-weighted mean " * PM[2.5] ~ (mu*g/m^3)),
       y = "Recording session", colour = NULL,
       caption = "Reference readings weighted by coincident personal monitoring duration.") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top", panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank())
print(p_reference)
ggsave(file.path(figure_dir, "personal_vs_reference.png"), p_reference,
       width = 7.5, height = 7, dpi = 300, bg = "white")
