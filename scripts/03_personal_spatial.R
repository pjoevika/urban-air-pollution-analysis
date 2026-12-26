library(tidyverse)
library(sf)
library(ggspatial)

personal <- readRDS("data/processed/personal_clean.rds")
personal_sf <- readRDS("data/processed/personal_spatial.rds")


# Inspect CRS
st_crs(personal_sf)

st_bbox(personal_sf)

personal |>
  summarise(
    min_lat = min(latitude, na.rm = TRUE),
    max_lat = max(latitude, na.rm = TRUE),
    min_lon = min(longitude, na.rm = TRUE),
    max_lon = max(longitude, na.rm = TRUE)
  )


# Sampling coverage map
p_sampling_map <- ggplot() +
  geom_sf(
    data = personal_sf,
    aes(colour = sampling_period),
    size = 0.5,
    alpha = 0.65
  ) +
  scale_colour_manual(
    values = c(
      "October" = "#187D82",
      "November" = "#D78B35"
    )
  ) +
  annotation_scale(
    location = "bl",
    width_hint = 0.25
  ) +
  annotation_north_arrow(
    location = "tr",
    which_north = "true"
  ) +
  labs(
    colour = "Sampling period",
    x = "Longitude",
    y = "Latitude"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank()
  )

print(p_sampling_map)

p_sampling_map_base <- p_sampling_map +
  annotation_map_tile(
    type = "osm",
    zoomin = 0
  )

p_sampling_map_base$layers <- c(
  tail(p_sampling_map_base$layers, 1),
  head(p_sampling_map_base$layers, -1)
)

print(p_sampling_map_base)


# Observed spatial distribution of PM2.5
coords <- st_coordinates(personal_sf)

spatial_grid <- personal_sf |>
  st_drop_geometry() |>
  mutate(
    x = coords[, 1],
    y = coords[, 2],
    grid_x = floor(x / 100) * 100 + 50,
    grid_y = floor(y / 100) * 100 + 50
  ) |>
  group_by(grid_x, grid_y) |>
  summarise(
    n_observations = n(),
    monitored_minutes = sum(duration_sec) / 60,
    mean_PM25 = if (sum(duration_sec) > 0) {
      weighted.mean(PM25, duration_sec)
    } else {
      NA_real_
    },
    .groups = "drop"
  ) |>
  filter(is.finite(mean_PM25)) |>
  st_as_sf(
    coords = c("grid_x", "grid_y"),
    crs = 26917
  )

p_spatial_exposure <- ggplot() +
  geom_sf(
    data = spatial_grid,
    aes(colour = mean_PM25),
    shape = 15,
    size = 2
  ) +
  scale_colour_viridis_c(
    option = "plasma",
    trans = "log10",
    breaks = c(1, 2, 5, 10, 20, 50, 100, 200)
  ) +
  annotation_scale(location = "bl") +
  annotation_north_arrow(
    location = "tr",
    which_north = "true"
  ) +
  labs(
    x = "Longitude",
    y = "Latitude",
    colour = expression(PM[2.5] ~ (mu*g/m^3))
  ) +
  theme_minimal(base_size = 12)

print(p_spatial_exposure)


# Final sampling coverage map
sampling_grid <- personal_sf |>
  st_drop_geometry() |>
  mutate(
    x = coords[, 1],
    y = coords[, 2],
    grid_x = floor(x / 100) * 100 + 50,
    grid_y = floor(y / 100) * 100 + 50
  ) |>
  distinct(sampling_period, grid_x, grid_y) |>
  st_as_sf(
    coords = c("grid_x", "grid_y"),
    crs = 26917
  )


map_theme <- theme_void(base_size = 11) +
  theme(
    legend.position = "bottom",
    plot.caption = element_text(
      size = 8,
      hjust = 0
    ),
    plot.margin = margin(12, 12, 12, 12)
  )


p_sampling_final <- ggplot() +
  annotation_map_tile(type = "osm", zoomin = 0) +
  geom_sf(
    data = sampling_grid,
    aes(fill = sampling_period),
    shape = 21,
    colour = "white",
    stroke = 0.2,
    size = 2
  ) +
  scale_fill_manual(
    values = c(
      "October" = "#187D82",
      "November" = "#D78B35"
    )
  ) +
  annotation_scale(
    location = "bl",
    width_hint = 0.25
  ) +
  annotation_north_arrow(
    location = "tr",
    height = grid::unit(0.8, "cm"),
    width = grid::unit(0.8, "cm")
  ) +
  labs(
    fill = "Sampling period",
    caption = "Basemap © OpenStreetMap contributors."
  ) +
  map_theme

ggsave(
  "figures/sampling_coverage.png",
  plot = p_sampling_final,
  width = 9,
  height = 8,
  dpi = 300,
  bg = "white"
)


# Final spatial concentration map
p_exposure_final <- ggplot() +
  annotation_map_tile(type = "osm", zoomin = 0) +
  geom_sf(
    data = spatial_grid,
    aes(fill = mean_PM25),
    shape = 21,
    colour = "white",
    stroke = 0.15,
    size = 2
  ) +
  scale_fill_viridis_c(
    option = "plasma",
    trans = "log10",
    breaks = c(1, 2, 5, 10, 20, 50, 100, 200)
  ) +
  annotation_scale(
    location = "bl",
    width_hint = 0.25
  ) +
  annotation_north_arrow(
    location = "tr",
    height = grid::unit(0.8, "cm"),
    width = grid::unit(0.8, "cm")
  ) +
  labs(
    fill = expression(PM[2.5] ~ (mu*g/m^3)),
    caption = paste(
      "Observed time-weighted concentrations in 100-m grid cells.",
      "Basemap © OpenStreetMap contributors.",
      sep = "\n"
    )
  ) +
  map_theme

ggsave(
  "figures/spatial_exposure.png",
  plot = p_exposure_final,
  width = 9,
  height = 8,
  dpi = 300,
  bg = "white"
)
