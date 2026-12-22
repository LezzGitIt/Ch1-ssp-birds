## PhD birds in silvopastoral landscapes ##
# Terrain slope and topographic position around each point-count location in Meta, the Slope and TopoPos nodes of the time DAG (user, 2026-12-20): forest persists on slopes, which constrains where programs could place forest points (slope's land-use arrows), and valley vs ridge position is the microclimate gradient that may affect occupancy directly (TopoPos -> occupancy, the models' one terrain term); the foothill points carry nearly all the variation (most llanos points lie on slopes under 2 degrees)

### Slope rather than a ruggedness index: averaged within 100 m of a 30 m DEM, the terrain ruggedness index (mean elevation difference to the 8 neighbouring cells) and slope are the same variable (r = 1.00 at these locations), and slope is in interpretable units (degrees)
# The DEM is FABDEM (forest- and building-removed Copernicus DEM, 30 m), downloaded for the Piedemonte by the wrangling repo; its derived stream layer was inaccurate at small scales, but slope comes straight from the elevation surface
# Elevation at the point also comes from FABDEM rather than the wrangled Elev, which is SRTM, a surface model that reads canopy top: at the 207 locations SRTM minus FABDEM has median 5.5 m at forest points vs 1.9-2.6 m at open points, so a within-farm deviation from SRTM would carry canopy height into an elevation term
### Topographic position at 500 m: mean elevation within 100 m minus the mean within 500 m (negative = lower than the surroundings, valley side); 500 m rather than 1 km, which measures broad landform and adds DAG test failures (user, 2026-12-20, fixed on mechanism, not fit)
# On flat ground the difference is within FABDEM's error, and forest points there read about 0.4 m higher than open points (FABDEM's median error under dense canopy is 0.45 m), so it is set to 0 where relief (SD of elevation within 500 m) is below 3 m, about FABDEM's mean absolute error in forests (2.88 m; Hawker et al. 2022, Environ. Res. Lett. 17:024016); the cutoff barely matters, since the variation is in the foothills: cutoffs of 2, 3 and 5 m and a smooth reliability weight relief^2 / (relief^2 + 2.88^2) all correlate >= 0.998 with each other (user chose the cutoff as easier to explain, 2026-12-20)
# Output: one row per location (Id_survey_no_dc), read by the occupancy models' data build and the time DAG's local tests

# Load libraries ----
library(tidyverse)
library(terra)

# Configuration ----
Stacked_list_path <- "Derived/Rdata/Model_input/Stacked/msOcc_l_meta_271_dat0212.rds"
Dem_path <- "../Ssp-bird-data-wrangling/Derived/Geospatial/DEM/fabdem/fabdem_piedemonte.tif"
## The stacked list's coordinates are UTM zone 18N (checked below against its elevation column)
Coords_crs <- "EPSG:32618"
Slope_radius_m <- 100
Tpi_inner_radius_m <- 100
Tpi_outer_radius_m <- 500
Tpi_min_relief_m <- 3
Out_path <- "Derived/Excels/Model_inputs/Terrain_by_location.csv"

# Slope and topographic position ----
## One row per location from the stacked list (every species set shares its locations)
stacked <- readRDS(Stacked_list_path)
locs <- tibble(Id_survey_no_dc = as.character(stacked$occ.covs$Id_survey_no_dc), X = stacked$coords[, "X"], Y = stacked$coords[, "Y"], Elev_scaled = stacked$occ.covs$Elev) %>%
  distinct(Id_survey_no_dc, .keep_all = TRUE)
pts <- vect(locs, geom = c("X", "Y"), crs = Coords_crs)
## Crop the DEM to the points (plus about 5 km) and project it to metres, so slope and the buffer are in metres
dem <- rast(Dem_path)
dem <- crop(dem, ext(project(pts, crs(dem))) + 0.05) %>% project(Coords_crs, res = 30)
slope <- terrain(dem, "slope", unit = "degrees")
locs <- locs %>%
  mutate(Dem_elev_m = extract(dem, pts)[, 2],
         Slope_deg = extract(slope, buffer(pts, Slope_radius_m), fun = mean, na.rm = TRUE)[, 2],
         Elev_sd_500_m = extract(dem, buffer(pts, Tpi_outer_radius_m), fun = sd, na.rm = TRUE)[, 2],
         Tpi_500_raw_m = extract(dem, buffer(pts, Tpi_inner_radius_m), fun = mean, na.rm = TRUE)[, 2] - extract(dem, buffer(pts, Tpi_outer_radius_m), fun = mean, na.rm = TRUE)[, 2],
         Tpi_500_m = if_else(Elev_sd_500_m < Tpi_min_relief_m, 0, Tpi_500_raw_m))
## The DEM's elevation must match the stacked list's elevation column (scaled), or the coordinates are in the wrong CRS
stopifnot(!anyNA(select(locs, Slope_deg, Tpi_500_m)), cor(locs$Dem_elev_m, locs$Elev_scaled) > 0.99)

# Save ----
terrain <- locs %>%
  select(Id_survey_no_dc, Slope_deg, Tpi_500_m, Tpi_500_raw_m, Elev_sd_500_m, Dem_elev_m) %>%
  mutate(across(-Id_survey_no_dc, \(x) round(x, 3))) %>%
  arrange(Id_survey_no_dc)
write_csv(terrain, Out_path)
cat("Locations:", nrow(terrain), "| slope (degrees) median", median(terrain$Slope_deg), "| 90th percentile", quantile(terrain$Slope_deg, 0.9), "| max", max(terrain$Slope_deg), "\n")
cat("Topographic position (m) 10th / 50th / 90th percentile", quantile(terrain$Tpi_500_m, c(0.1, 0.5, 0.9)), "| set to 0 on flat ground:", sum(terrain$Elev_sd_500_m < Tpi_min_relief_m), "| cor with uncut", round(cor(terrain$Tpi_500_m, terrain$Tpi_500_raw_m), 3), "\n")
