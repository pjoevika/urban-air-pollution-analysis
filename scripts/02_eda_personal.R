library(tidyverse)
library(lubridate)
library(sf)

personal <- readRDS("data/processed/personal_clean.rds")
personal_sf <- readRDS("data/processed/personal_spatial.rds")

# Overall summary statistics
overall_summary <- personal |>
  summarise(
    n_observations = n(),
    n_sessions = n_distinct(session_id),
    n_sampling_days = n_distinct(date),
    monitored_hours = sum(duration_sec) / 3600,
    mean_PM25 = mean(PM25),
    weighted_mean_PM25 = weighted.mean(PM25, duration_sec),
    median_PM25 = median(PM25),
    sd_PM25 = sd(PM25),
    IQR_PM25 = IQR(PM25),
    min_PM25 = min(PM25),
    max_PM25 = max(PM25),
    p95_PM25 = quantile(PM25, 0.95)
  )

print(overall_summary, width = Inf)

# Contextual annotation coverage
coverage_summary <- personal |>
  group_by(indoor_outdoor) |>
  summarise(
    n_observations = n(),
    monitored_hours = sum(duration_sec) / 3600,
    .groups = "drop"
  ) |>
  mutate(
    observation_pct = 100 * n_observations / sum(n_observations),
    duration_pct = 100 * monitored_hours / sum(monitored_hours)
  )

print(coverage_summary, width = Inf)

# Temporal sampling coverage
daily_coverage <- personal |>
  group_by(date, indoor_outdoor) |>
  summarise(
    monitored_hours = sum(duration_sec) / 3600,
    .groups = "drop"
  ) |>
  mutate(
    indoor_outdoor = factor(
      indoor_outdoor,
      levels = c("Indoor", "Outdoor", "Unknown")
    )
  )

p_coverage <- ggplot(
  daily_coverage,
  aes(
    x = factor(date),
    y = monitored_hours,
    fill = indoor_outdoor
  )
) +
  geom_col(width = 0.7) +
  scale_fill_manual(
    values = c(
      "Indoor" = "#187D82",
      "Outdoor" = "#D78B35",
      "Unknown" = "#939BA5"
    )
  ) +
  labs(
    x = NULL,
    y = "Monitoring duration (hours)",
    fill = "Environment"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "top",
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

p_coverage

# Time-weighted percentiles
weighted_quantile <- function(x, w, p) {
  
  valid <- is.finite(x) & is.finite(w) & w > 0
  
  x <- x[valid]
  w <- w[valid]
  
  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  
  cumulative_weight <- cumsum(w) / sum(w)
  
  x[which(cumulative_weight >= p)[1]]
}

distribution_summary <- personal |>
  summarise(
    weighted_mean = weighted.mean(PM25, duration_sec),
    weighted_p25 = weighted_quantile(PM25, duration_sec, 0.25),
    weighted_median = weighted_quantile(PM25, duration_sec, 0.50),
    weighted_p75 = weighted_quantile(PM25, duration_sec, 0.75),
    weighted_p95 = weighted_quantile(PM25, duration_sec, 0.95),
    weighted_p99 = weighted_quantile(PM25, duration_sec, 0.99),
    maximum = max(PM25)
  )

print(distribution_summary, width = Inf)

# Visualize the distribution
p_distribution <- ggplot(
  personal,
  aes(x = PM25, weight = duration_sec / 3600)
) +
  geom_histogram(
    bins = 35,
    fill = "#187D82",
    color = "white",
    linewidth = 0.3
  ) +
  geom_vline(
    xintercept = distribution_summary$weighted_median,
    color = "#333333",
    linetype = "dashed",
    linewidth = 0.8
  ) +
  geom_vline(
    xintercept = distribution_summary$weighted_mean,
    color = "#D78B35",
    linewidth = 0.8
  ) +
  scale_x_log10(
    breaks = c(1, 2, 5, 10, 20, 50, 100, 200, 400)
  ) +
  labs(
    x = expression(PM[2.5] ~ concentration ~ (mu*g/m^3)),
    y = "Monitoring duration (hours)",
    caption = "Dashed line: weighted median; orange line: weighted mean."
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    plot.caption = element_text(hjust = 0)
  )

print(p_distribution)

# Quantifying high-concentration episodes
high_exposure_summary <- personal |>
  summarise(
    minutes_above_50 =
      sum(duration_sec[PM25 > 50]) / 60,
    
    pct_time_above_50 =
      100 * sum(duration_sec[PM25 > 50]) /
      sum(duration_sec),
    
    minutes_above_100 =
      sum(duration_sec[PM25 > 100]) / 60,
    
    pct_time_above_100 =
      100 * sum(duration_sec[PM25 > 100]) /
      sum(duration_sec)
  )

print(high_exposure_summary, width = Inf)

# save graph for report
dir.create("figures", showWarnings = FALSE)

ggsave(
  "figures/pm25_distribution.png",
  plot = p_distribution,
  width = 7,
  height = 4.5,
  dpi = 300
)


# Indoor vs Outdoor comparison
environment_summary <- personal |>
  filter(indoor_outdoor %in% c("Indoor", "Outdoor")) |>
  group_by(indoor_outdoor) |>
  summarise(
    n_observations = n(),
    n_sessions = n_distinct(session_id),
    monitored_hours = sum(duration_sec) / 3600,
    weighted_mean = weighted.mean(PM25, duration_sec),
    weighted_p25 = weighted_quantile(PM25, duration_sec, 0.25),
    weighted_median = weighted_quantile(PM25, duration_sec, 0.50),
    weighted_p75 = weighted_quantile(PM25, duration_sec, 0.75),
    weighted_p95 = weighted_quantile(PM25, duration_sec, 0.95),
    maximum = max(PM25),
    .groups = "drop"
  )

print(environment_summary, width = Inf)

# Detailed microenvironment comparison
microenvironment_summary <- personal |>
  filter(
    indoor_outdoor %in% c("Indoor", "Outdoor"),
    microenvironment != "Unknown"
  ) |>
  group_by(indoor_outdoor, microenvironment) |>
  summarise(
    n_observations = n(),
    n_sessions = n_distinct(session_id),
    monitored_minutes = sum(duration_sec) / 60,
    weighted_mean = weighted.mean(PM25, duration_sec),
    weighted_median = weighted_quantile(PM25, duration_sec, 0.50),
    weighted_p25 = weighted_quantile(PM25, duration_sec, 0.25),
    weighted_p75 = weighted_quantile(PM25, duration_sec, 0.75),
    weighted_p95 = weighted_quantile(PM25, duration_sec, 0.95),
    maximum = max(PM25),
    .groups = "drop"
  ) |>
  arrange(desc(weighted_mean))

print(microenvironment_summary, n = Inf, width = Inf)


# Visualization for REPORT
micro_plot_data <- microenvironment_summary |>
  mutate(
    environment_label = sprintf(
      "%s (%.1f min; %d sessions)",
      microenvironment,
      monitored_minutes,
      n_sessions
    ),
    environment_label = reorder(
      environment_label,
      weighted_mean
    )
  )

p_micro <- ggplot(
  micro_plot_data,
  aes(
    y = environment_label,
    colour = indoor_outdoor
  )
) +
  geom_segment(
    aes(
      x = weighted_p25,
      xend = weighted_p75,
      yend = environment_label
    ),
    linewidth = 3,
    alpha = 0.35
  ) +
  geom_point(
    aes(
      x = weighted_median,
      shape = "Weighted median"
    ),
    size = 3
  ) +
  geom_point(
    aes(
      x = weighted_mean,
      shape = "Weighted mean"
    ),
    size = 3
  ) +
  scale_colour_manual(
    values = c(
      "Indoor" = "#187D82",
      "Outdoor" = "#D78B35"
    )
  ) +
  scale_shape_manual(
    values = c(
      "Weighted median" = 16,
      "Weighted mean" = 18
    )
  ) +
  labs(
    x = expression(PM[2.5] ~ concentration ~ (mu*g/m^3)),
    y = NULL,
    colour = "Environment",
    shape = "Statistic",
    caption = "Horizontal intervals represent time-weighted interquartile ranges."
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "top",
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  )

ggsave(
  "figures/microenvironment_comparison.png",
  plot = p_micro,
  width = 9,
  height = 5.5,
  dpi = 300
)
print(p_micro)


# Investigate specific exposure events
peak_review <- personal |>
  group_by(session_id, session_name) |>
  slice_max(PM25, n = 1, with_ties = FALSE) |>
  ungroup() |>
  select(
    session_id,
    session_name,
    timestamp,
    PM25,
    indoor_outdoor,
    microenvironment,
    sub_environment,
    annotation_confidence,
    field_note
  ) |>
  arrange(desc(PM25))

print(peak_review, n = Inf, width = Inf)


# Selected exposure events
case_window_path <- "data/private_case_windows.csv"
if (file.exists(case_window_path)) {
case_windows <- read_csv(case_window_path,
  col_types = cols(.default = col_character()), show_col_types = FALSE) |>
  mutate(
    across(
      c(start_time, end_time),
      ~ ymd_hms(.x, tz = "America/Toronto")
    ),
    case = factor(case, levels = unique(case))
  )


case_data <- personal |>
  select(-any_of(c("start_time", "end_time"))) |>
  inner_join(
    case_windows,
    join_by(
      session_id,
      timestamp >= start_time,
      timestamp < end_time
    )
  ) |>
  group_by(case) |>
  arrange(timestamp, .by_group = TRUE) |>
  mutate(
    time_gap = as.numeric(
      difftime(timestamp, lag(timestamp), units = "secs")
    ),
    segment = cumsum(
      coalesce(time_gap > 2 * nominal_interval_sec, FALSE)
    )
  ) |>
  ungroup()


# TIME SERIES plot
p_cases <- ggplot(
  case_data,
  aes(
    x = timestamp,
    y = PM25,
    colour = indoor_outdoor,
    group = interaction(case, segment)
  )
) +
  geom_line(linewidth = 0.4) +
  facet_wrap(
    ~ case,
    scales = "free",
    ncol = 2
  ) +
  scale_x_datetime(date_labels = "%H:%M") +
  scale_colour_manual(
    values = c(
      "Indoor" = "#187D82",
      "Outdoor" = "#D78B35",
      "Unknown" = "#939BA5"
    )
  ) +
  labs(
    x = "Local time",
    y = expression(PM[2.5] ~ concentration ~ (mu*g/m^3)),
    colour = "Environment",
    caption = "Panels use independent axis scales."
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

p_cases_final <- p_cases +
  facet_wrap(
    ~ case,
    scales = "free",
    ncol = 2,
    labeller = as_labeller(c(
      "Subway and station transition" = "Subway transition",
      "UTSC campus transitions" = "UTSC campus",
      "Residential monitoring" = "Residential monitoring",
      "Leaving the residence" = "Leaving home"
    ))
  ) +
  scale_x_datetime(
    date_labels = "%H:%M",
    breaks = scales::breaks_pretty(n = 4),
    guide = guide_axis(check.overlap = TRUE)
  ) +
  theme(
    legend.title = element_blank(),
    strip.text = element_text(size = 11, face = "bold"),
    plot.margin = margin(8, 12, 8, 8)
  )

print(p_cases_final)

ggsave(
  "figures/selected_exposure_events.png",
  plot = p_cases_final,
  width = 9,
  height = 6.5,
  dpi = 300
)
} else {
  message("Skipping private event plots: no private case-window file.")
}
