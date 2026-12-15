## PhD birds in silvopastoral landscapes ##
# Canopy-weighted silvopasture cover within 300 m, within each point's 50 m disc and in the ring from 50 to 300 m, the land-cover composition of each 50 m disc by class (forest, pasture, live fence, dispersed trees, other), the number of digitized isolated trees within 300 m, and the canopy-weighted polygons of each land-cover layer, for the Meta point counts; the area-based silvopasture cover (ssp) counts a sparse dispersed-tree stand like a dense one, which overstates dispersed-tree canopy about threefold.

### The calculation (canopy weights by silvopasture type, matching of land-cover periods to surveys, check against the area-based ssp) moved to Farm_diversity's Scripts/00c_ssp_canopy.R on 2026-12-06, which computes it for every point in every ecoregion; this script filters its outputs to Meta and writes them where this repo's scripts read them, then draws the figures.

# Load libraries ----
library(sf)
library(tidyverse)
library(cowplot)
ggplot2::theme_set(cowplot::theme_cowplot())

# Configuration ----
## Outputs of Farm_diversity's Scripts/00c_ssp_canopy.R (every point; Department column)
Fd_dir <- "../Farm_diversity/Derived/"
Fd_survey_csv <- paste0(Fd_dir, "Excels/Ssp_canopy_by_survey.csv")
Fd_trees_csv <- paste0(Fd_dir, "Excels/Isolated_trees_by_point.csv")
Fd_disc_layer_csv <- paste0(Fd_dir, "Excels/Disc_composition_by_layer.csv")
Fd_polys <- paste0(Fd_dir, "Geospatial/Lc_polys_canopy.gpkg")
Fd_uncropped <- paste0(Fd_dir, "Geospatial/Lc_uncropped_canopy.gpkg")
Wrangling_dir <- "../Ssp-bird-data-wrangling/Derived/"
Buffer_m <- 300
Out_csv <- "Derived/Excels/Model_inputs/Ssp_canopy_by_survey.csv"
Trees_csv <- "Derived/Excels/Canopy/Isolated_trees_by_location.csv"
## Polygons with their canopy weights, for the 50 m grid of local land cover
Polys_out <- "Derived/Geospatial/Lc_polys_canopy_meta.gpkg"
## Each layer before it was cropped to the buffers and snapped, kept where it touches a Meta point's 300 m buffer, with its canopy weights
Uncropped_out <- "Derived/Geospatial/Lc_uncropped_canopy_meta.gpkg"
## The 50 m disc composition of every point in every land-cover layer, to flag points whose land cover changed between layers
Disc_layer_csv <- "Derived/Excels/Canopy/Disc_composition_by_layer.csv"
Fig_dir <- "Figures/Silvopasture_canopy"
dir.create(Fig_dir, showWarnings = FALSE)

# Meta subset ----
Pc_locs <- st_read(paste0(Wrangling_dir, "Geospatial/shp/Pc_locs_dc.gpkg"), quiet = TRUE) |>
  filter(Department == "Meta")
## Farm_diversity exports one row per point and survey year; in Meta every year group takes one land-cover layer, so one row per point and year group
Event_ssp <- read_csv(Fd_survey_csv, col_types = cols(Id_survey = "c", Year_grp = "c")) |>
  filter(Department == "Meta") |>
  select(-c(Department, Year)) |>
  distinct()
stopifnot(!anyDuplicated(Event_ssp[c("Id_survey", "Year_grp")]))
write_csv(Event_ssp, Out_csv)
Tree_counts <- read_csv(Fd_trees_csv, show_col_types = FALSE) |>
  filter(Department == "Meta") |>
  select(-Department)
write_csv(Tree_counts, Trees_csv)
## Dispersed-tree stand summaries in the 300 m buffer of each point and layer, for the isolated-tree figure
Disc_layer <- read_csv(Fd_disc_layer_csv, show_col_types = FALSE) |>
  filter(Department == "Meta")
Disc_layer |>
  select(-c(Department, Stand_pct, N_small_stands)) |>
  write_csv(Disc_layer_csv)
## Polygon ids renumbered within Meta, in the same layer order
st_read(Fd_polys, quiet = TRUE) |>
  filter(Department == "Meta") |>
  mutate(Poly_id = row_number()) |>
  select(-Department) |>
  st_write(Polys_out, delete_dsn = TRUE, quiet = TRUE)
Uncropped <- st_read(Fd_uncropped, quiet = TRUE)
Uncropped |>
  st_filter(st_union(st_buffer(st_transform(Pc_locs, st_crs(Uncropped)), Buffer_m))) |>
  mutate(Poly_id = row_number()) |>
  st_write(Uncropped_out, delete_dsn = TRUE, quiet = TRUE)

# Figures ----
## Canopy-weighted vs area-based ssp, one point per point count and year-group
Cw_plot <- ggplot(Event_ssp, aes(ssp, Ssp_cw)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(alpha = 0.4) +
  labs(x = "Silvopasture cover within 300 m, area-based (%)", y = "Silvopasture canopy cover within 300 m (%)")
ggsave(file.path(Fig_dir, "Ssp_canopy_vs_area.png"), Cw_plot, width = 6, height = 5.5, bg = "white")
print(Cw_plot)

## Isolated-tree count by farm, one value per location (farms surveyed by several institutions carry one Id_group per institution, so the farm is Id_group without its institution prefix), raw and per 10 ha of pasture within 300 m (pasture share averaged over the location's year-groups), to look for farms digitized differently: trees are left standing in pasture, so a farm with much pasture but few digitized trees suggests trees drawn as stands or not drawn
Buffer_ha <- pi * Buffer_m^2 / 1e4
Tree_locs <- read_csv("../Farm_diversity/Derived/Excels/Event_covs_lsm.csv", show_col_types = FALSE) |>
  distinct(Id_survey, Year_grp, intpast) |>
  summarise(Pasture_pct = mean(intpast), .by = Id_survey) |>
  right_join(Tree_counts, by = "Id_survey") |>
  ## Dispersed-tree stands (crowns excluded) averaged over the land-cover periods: share of the 300 m buffer and number of stands < 500 m2, the other way a digitizer could have drawn isolated trees
  left_join(summarise(Disc_layer, Stand_pct = mean(Stand_pct), N_small_stands = mean(N_small_stands), .by = Id_survey), by = "Id_survey") |>
  left_join(distinct(read_csv(paste0(Wrangling_dir, "Excels/Site_covs.csv"), show_col_types = FALSE), Id_survey_no_dc, Habitat), by = join_by(Id_survey == Id_survey_no_dc)) |>
  mutate(Location = str_remove(Id_survey, "^[A-Z]+-"), Farm = str_remove(Id_group, "^[A-Z]+-")) |>
  filter(!is.na(Pasture_pct)) |>
  summarise(Tree_n = first(Tree_n), Pasture_pct = mean(Pasture_pct), Stand_pct = mean(Stand_pct, na.rm = TRUE), N_small_stands = mean(N_small_stands, na.rm = TRUE), .by = c(Farm, Location)) |>
  mutate(Trees_per_10ha_pasture = if_else(Pasture_pct > 0, Tree_n / (Buffer_ha * Pasture_pct / 100) * 10, NA_real_),
         Program = if_else(str_starts(Farm, "AD"), "Distance farms (GAICA)", "Monitoring farms"))
Tree_farm_plot <- Tree_locs |>
  mutate(Farm = fct_reorder(Farm, Tree_n, median)) |>
  pivot_longer(c(Tree_n, Trees_per_10ha_pasture), names_to = "Measure", values_to = "Value") |>
  mutate(Measure = recode(Measure, Tree_n = "Digitized isolated trees within 300 m", Trees_per_10ha_pasture = "Per 10 ha of pasture within 300 m")) |>
  ggplot(aes(Value, Farm, colour = Program)) +
  geom_boxplot(outlier.shape = NA, colour = "grey60") +
  geom_jitter(height = 0.15, width = 0, alpha = 0.7) +
  facet_wrap(~Measure, scales = "free_x") +
  labs(x = NULL, y = NULL, colour = NULL) +
  theme(legend.position = "top")
ggsave(file.path(Fig_dir, "Isolated_trees_by_farm.png"), Tree_farm_plot, width = 10, height = 7, bg = "white")
print(Tree_farm_plot)

# Report ----
cat("\nIsolated trees within 300 m, by farm (one value per location):\n")
Tree_locs |>
  summarise(Trees_per_10ha_pasture = round(10 * sum(Tree_n) / sum(Buffer_ha * Pasture_pct / 100), 1), N_locs = n(), Median = median(Tree_n), Max = max(Tree_n), Share_zero = round(mean(Tree_n == 0), 2), Pasture_pct = round(median(Pasture_pct)), Stand_pct = round(median(Stand_pct), 1), Small_stands = round(median(N_small_stands), 1), .by = c(Program, Farm)) |>
  arrange(Trees_per_10ha_pasture) |>
  print(n = Inf, width = Inf)
cat("\nCanopy-weighted vs area-based ssp: r =", round(cor(Event_ssp$ssp, Event_ssp$Ssp_cw), 3), "; mean", round(mean(Event_ssp$Ssp_cw), 2), "vs", round(mean(Event_ssp$ssp), 2), "%\n")
