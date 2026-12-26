library(tidyverse)
library(lubridate)
library(sf)
library(RANN)

dir.create("outputs", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("data/reference_station", recursive = TRUE, showWarnings = FALSE)
tz_local <- "America/Toronto"

read_campus <- function(path) {
  d <- read_csv(path, col_types = cols(timestamp = col_character(),
                                        date = col_character(),
                                        .default = col_guess()),
                show_col_types = FALSE)
  names(d)[1] <- "row_id"
  d <- d |> mutate(timestamp = ymd_hms(timestamp, tz = tz_local),
                   date = as.Date(date))
  stopifnot(!anyNA(d$timestamp), !anyNA(d$date),
            all(as.Date(d$timestamp, tz = tz_local) == d$date),
            !anyDuplicated(d$row_id),
            all(is.finite(d$lat)), all(is.finite(d$lon)),
            all(between(d$lat, -90, 90)), all(between(d$lon, -180, 180)))
  d
}
campus_train <- read_campus("data/campus/train.csv")
campus_test <- read_campus("data/campus/test.csv")
stopifnot(all(is.finite(campus_train$pm2_5)), all(campus_train$pm2_5 >= 0))
stopifnot(!"pm2_5" %in% names(campus_test))

# 1. Audit available predictors and the train/test distribution shift.
missing_summary <- map_dfr(names(campus_train), function(v) {
  tibble(variable = v,
         missing = sum(is.na(campus_train[[v]])),
         missing_pct = 100 * mean(is.na(campus_train[[v]])),
         available_in_test = v %in% names(campus_test))
})
campus_dataset_summary <- bind_rows(
  Train = campus_train, Test = campus_test, .id = "dataset"
) |> group_by(dataset) |>
  summarise(n = n(), n_dates = n_distinct(date),
            first_date = min(date), last_date = max(date),
            min_lat = min(lat), max_lat = max(lat),
            min_lon = min(lon), max_lon = max(lon),
            n_duplicate_keys = sum(duplicated(paste(timestamp, lat, lon))),
            .groups = "drop")

campus_target_summary <- campus_train |>
  summarise(n = n(), mean = mean(pm2_5), sd = sd(pm2_5),
            min = min(pm2_5), p25 = quantile(pm2_5, .25),
            median = median(pm2_5), p75 = quantile(pm2_5, .75),
            p95 = quantile(pm2_5, .95), max = max(pm2_5),
            n_zero = sum(pm2_5 == 0))

campus_date_summary <- full_join(
  campus_train |> group_by(date) |>
    summarise(n_train = n(), mean_PM25 = mean(pm2_5),
              median_PM25 = median(pm2_5),
              p25 = quantile(pm2_5, .25), p75 = quantile(pm2_5, .75),
              p95 = quantile(pm2_5, .95), .groups = "drop"),
  campus_test |> count(date, name = "n_test"), by = "date"
) |> mutate(across(c(n_train, n_test), ~ replace_na(.x, 0L))) |>
  arrange(date)

campus_date_overlap <- tibble(
  train_days = n_distinct(campus_train$date),
  test_days = n_distinct(campus_test$date),
  overlapping_days = sum(unique(campus_test$date) %in% campus_train$date),
  unseen_test_days = sum(!unique(campus_test$date) %in% campus_train$date),
  unseen_test_rows = sum(!campus_test$date %in% campus_train$date),
  unseen_test_pct = 100 * mean(!campus_test$date %in% campus_train$date)
)

# 2. Project both datasets using the same CRS and coordinate origin.
project_campus <- function(d) {
  s <- st_as_sf(d, coords = c("lon", "lat"), crs = 4326, remove = FALSE) |>
    st_transform(26917)
  xy <- st_coordinates(s)
  d |> mutate(easting = xy[, 1], northing = xy[, 2],
              hour_decimal = hour(timestamp) + minute(timestamp)/60 +
                second(timestamp)/3600,
              weekday = wday(timestamp, week_start = 1),
              weekend = as.integer(weekday >= 6),
              utc_hour_end = floor_date(with_tz(timestamp, "UTC"), "hour") +
                hours(1))
}
campus_train <- project_campus(campus_train)
campus_test <- project_campus(campus_test)

xy_train <- as.matrix(select(campus_train, easting, northing))
xy_test <- as.matrix(select(campus_test, easting, northing))
test_nn <- RANN::nn2(xy_train, xy_test, k = 1)$nn.dists[,1]
campus_test_spatial_support <- tibble(
  min_m = min(test_nn), median_m = median(test_nn),
  p95_m = unname(quantile(test_nn, .95)), max_m = max(test_nn),
  pct_within_10m = 100 * mean(test_nn <= 10))
# All distances above refer to training locations pooled over different dates.

# 3. Check which personal sessions appear in the compiled training set.
# Exact local timestamp plus coordinates rounded to six decimal places.
# This is a conservative match, not proof that nonmatched rows are independent.
personal <- readRDS("data/processed/personal_clean.rds")
train_keys <- campus_train |>
  transmute(timestamp, lat_key = round(lat, 6),
            lon_key = round(lon, 6), compiled_PM25 = pm2_5) |>
  distinct(timestamp, lat_key, lon_key, .keep_all = TRUE)

personal_campus_candidates <- personal |>
  filter(gps_valid,
         between(latitude, min(campus_train$lat), max(campus_train$lat)),
         between(longitude, min(campus_train$lon), max(campus_train$lon))) |>
  mutate(lat_key = round(latitude, 6), lon_key = round(longitude, 6)) |>
  left_join(train_keys, by = c("timestamp", "lat_key", "lon_key"),
            relationship = "many-to-one") |>
  mutate(in_compiled = !is.na(compiled_PM25))

personal_campus_overlap <- personal_campus_candidates |>
  group_by(session_id, session_name) |>
  summarise(n_in_campus_bbox = n(),
            n_exact_key_matches = sum(in_compiled),
            pct_exact_key_matches = 100 * mean(in_compiled),
            n_explicit_campus_labels = sum(microenvironment %in%
                                            c("Campus indoor", "Campus outdoor")),
            n_matching_values = sum(in_compiled & abs(PM25 - compiled_PM25) < .001,
                                    na.rm = TRUE), .groups = "drop")

# No personal observations are appended automatically.
# The bounding box is not a campus boundary, and partially matching sessions
# can include duplicates or near-duplicates. Review session-level audit first.
write_csv(personal_campus_overlap, "outputs/campus_personal_overlap.csv")

# 4. Exploratory figures.
theme_report <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")

coverage_cells <- bind_rows(
  Train = select(campus_train, easting, northing),
  Test = select(campus_test, easting, northing), .id = "dataset"
) |>
  mutate(x = floor(easting/25)*25 + 12.5,
         y = floor(northing/25)*25 + 12.5) |>
  count(dataset, x, y)

p_campus_coverage <- ggplot(coverage_cells, aes(x, y, fill = n)) +
  geom_tile(width = 25, height = 25) +
  facet_wrap(~dataset) + coord_equal() +
  scale_fill_viridis_c(trans = "log10", name = "Records per cell") +
  labs(x = "Easting (m)", y = "Northing (m)") + theme_report

p_campus_dates <- campus_date_summary |>
  select(date, Train = n_train, Test = n_test) |>
  pivot_longer(-date, names_to = "dataset", values_to = "n") |>
  ggplot(aes(date, n, fill = dataset)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = c(Train = "#187D82", Test = "#D78B35")) +
  scale_x_date(date_breaks = "1 week", date_labels = "%b %d") +
  labs(x = NULL, y = "Number of records", fill = NULL) + theme_report +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p_campus_daily <- campus_date_summary |>
  filter(n_train > 0) |>
  ggplot(aes(date, median_PM25)) +
  geom_linerange(aes(ymin = p25, ymax = p75), colour = "#187D82") +
  geom_point(colour = "#187D82", size = 1.9) +
  geom_point(aes(y = mean_PM25), colour = "#D78B35", shape = 18, size = 2.2) +
  scale_x_date(date_breaks = "1 week", date_labels = "%b %d") +
  labs(x = NULL, y = expression("PM"[2.5]~(mu*g/m^3)),
       caption = "Teal: median and IQR. Orange diamonds: arithmetic mean.") +
  theme_report + theme(axis.text.x = element_text(angle = 45, hjust = 1))

p_campus_concentrations <- campus_train |>
  mutate(x = floor(easting/25)*25 + 12.5,
         y = floor(northing/25)*25 + 12.5) |>
  group_by(x, y) |> summarise(mean_PM25 = mean(pm2_5),
                            .groups = "drop") |>
  ggplot(aes(x, y, fill = mean_PM25)) +
  geom_tile(width = 25, height = 25) + coord_equal() +
  scale_fill_viridis_c(option = "plasma", name = expression("PM"[2.5]~(mu*g/m^3))) +
  labs(x = "Easting (m)", y = "Northing (m)",
       caption = "Observed arithmetic cell means pooled across sampling dates.") +
  theme_report

ggsave("figures/campus_sampling_coverage.png", p_campus_coverage,
       width = 8, height = 5, dpi = 300, bg = "white")
ggsave("figures/campus_sampling_dates.png", p_campus_dates,
       width = 8, height = 4, dpi = 300, bg = "white")
ggsave("figures/campus_daily_PM25.png", p_campus_daily,
       width = 8, height = 4, dpi = 300, bg = "white")
ggsave("figures/campus_observed_PM25.png", p_campus_concentrations,
       width = 6.5, height = 6, dpi = 300, bg = "white")

# 5. Candidate external temporal covariate, subject to Kaggle competition rules.
# Same Toronto Downtown OpenAQ location as Aim 1. Do not use in a submitted
# model unless publicly available external covariates are permitted.
# To skip downloads, change this setting to FALSE.
download_reference <- TRUE
campus_train$station_PM25 <- NA_real_
campus_test$station_PM25 <- NA_real_
if (download_reference) {
  days <- sort(unique(format(c(campus_train$utc_hour_end,
                               campus_test$utc_hour_end),
                             tz = "UTC", format = "%Y-%m-%d")))
  get_day <- function(day) {
    compact <- gsub("-", "", day)
    url <- paste0("https://openaq-data-archive.s3.amazonaws.com/records/csv.gz/",
                  "locationid=7570/year=", substr(day,1,4),
                  "/month=", substr(day,6,7), "/location-7570-", compact,
                  ".csv.gz")
    path <- file.path("data/reference_station",
                      paste0("location-7570-", compact, ".csv.gz"))
    tryCatch({
      if (!file.exists(path)) {
        tmp <- tempfile(fileext = ".csv.gz")
        on.exit(unlink(tmp), add = TRUE)
        if (download.file(url, tmp, mode = "wb", quiet = TRUE) != 0L)
          stop("Download failed")
        raw <- read_csv(tmp, show_col_types = FALSE,
                        col_types = cols(datetime = col_datetime(),
                                         value = col_double(), .default = col_guess()))
        if (!all(c("datetime","parameter","units","value","location_id") %in% names(raw)))
          stop("Unexpected columns")
        if (!file.copy(tmp, path)) stop("Cache write failed")
      } else {
        raw <- read_csv(path, show_col_types = FALSE,
                        col_types = cols(datetime = col_datetime(),
                                         value = col_double(), .default = col_guess()))
      }
      out <- raw |>
        filter(location_id == 7570, parameter == "pm25",
               units %in% c("µg/m³", "μg/m³", "ug/m3", "µg/m3"),
               !is.na(datetime), is.finite(value), value >= 0) |>
        transmute(utc_hour_end = with_tz(datetime, "UTC"),
                  station_PM25 = value) |> distinct()
      list(data = out, status = "available", date = day)
    }, error = function(e) {
      message(day, ": ", conditionMessage(e))
      list(data = tibble(utc_hour_end = as.POSIXct(character(), tz = "UTC"),
                         station_PM25 = numeric()),
           status = conditionMessage(e), date = day)
    })
  }
  downloaded <- map(days, get_day)
  station_download_audit <- map_dfr(downloaded, function(z)
    tibble(date = z$date, status = z$status, n_PM25 = nrow(z$data)))
  write_csv(station_download_audit, "outputs/campus_reference_download_audit.csv")
  campus_station <- map_dfr(downloaded, "data") |> distinct()
  # Drop ambiguous reference hours rather than averaging discordant sensor values.
  conflicting_hours <- campus_station |> count(utc_hour_end) |> filter(n > 1)
  campus_station <- campus_station |>
    anti_join(conflicting_hours, by = "utc_hour_end") |>
    filter(utc_hour_end == floor_date(utc_hour_end, "hour"))
  stopifnot(!anyDuplicated(campus_station$utc_hour_end))
  campus_train <- campus_train |> select(-station_PM25) |>
    left_join(campus_station, by = "utc_hour_end", relationship = "many-to-one")
  campus_test <- campus_test |> select(-station_PM25) |>
    left_join(campus_station, by = "utc_hour_end", relationship = "many-to-one")
}
campus_reference_coverage <- bind_rows(
  Train = select(campus_train, station_PM25),
  Test = select(campus_test, station_PM25), .id = "dataset"
) |> group_by(dataset) |>
  summarise(n = n(), matched = sum(is.finite(station_PM25)),
            pct_matched = 100 * matched/n, .groups = "drop")

# Save in original submission row order; preserve train-only fields for audit.
campus_train <- arrange(campus_train, row_id)
campus_test <- arrange(campus_test, row_id)
saveRDS(campus_train, "data/processed/campus_train_prepared.rds")
saveRDS(campus_test, "data/processed/campus_test_prepared.rds")
write_csv(missing_summary, "outputs/campus_missing_summary.csv")
write_csv(campus_dataset_summary, "outputs/campus_dataset_summary.csv")
write_csv(campus_date_summary, "outputs/campus_date_summary.csv")
write_csv(campus_target_summary, "outputs/campus_target_summary.csv")
write_csv(campus_date_overlap, "outputs/campus_date_overlap.csv")
write_csv(campus_test_spatial_support, "outputs/campus_test_spatial_support.csv")
write_csv(campus_reference_coverage, "outputs/campus_reference_coverage.csv")

print(campus_dataset_summary, width = Inf)
print(missing_summary, n = Inf, width = Inf)
print(campus_target_summary, width = Inf)
print(campus_date_overlap, width = Inf)
print(campus_test_spatial_support, width = Inf)
print(personal_campus_overlap, n = Inf, width = Inf)
print(campus_reference_coverage, width = Inf)
