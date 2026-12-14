## PhD birds in silvopastoral landscapes ##
# Grid intervention scenarios: silvopasture added to a farm's grid as real features placed at random in its pasture, in steps of canopy-weighted silvopasture over the farm grid, with every covariate the occupancy model reads recomputed at each grid cell's centre (the cell's habitat probabilities from the grid classifier, canopy-weighted silvopasture within 300 m and in the 50-300 m ring, forest within 300 m, distance to the forest edge, canopy cover and height within 1.5 km). Occupancy predictions at simulated point counts come later; this stage builds the edited maps and the cell covariates.

### Design decided with the user (2026-11-27/28): features drawn from what exists on all Meta farms in the grid (dispersed-tree stands as real polygons at their own canopy density, live fences as real digitized lines buffered and canopy-weighted by type, isolated trees as 4 m crowns), in the mix of silvopasture canopy on the grid (intensive silvopasture is not added), placed at random in the digitized pasture of unmasked cells, any part of a cell's pasture.
### Steps are percentage points of canopy-weighted silvopasture over the farm grid (number of cells times the cell area, the area the farm's point counts cover); each type's share of a step's canopy is fixed at the grid mix, and the last feature of a type is shrunk to meet its budget. Steps are nested within an allocation replicate: features are added in order and the map recorded as it passes each step.
### Feature sizes scale with the farm grid (user, 2026-11-28: by the area the point counts cover, not the true farm area): a drawn stand's area is multiplied by the farm's cell count over the median farm's, and a fence line's length by the square root of that ratio (the same linear scaling as the stand's outline); crowns are not scaled.
### Canopy cover and height within 1.5 km come from satellite maps (Potapov woody canopy cover and height, ~28 m), which barely see sparse silvopasture, so a conversion changes them by what the map shows over each land-cover class, not by its digitized canopy: each cell's mean map cover (and mean cover times height) is regressed, without intercept, on its digitized class areas, and converted ground changes the 1.5 km ring by its area times (class coefficient minus pasture coefficient) over the ring area; height stays the cover-weighted mean height. Working per cell absorbs sub-pixel features and the maps' few-metre misregistration.

# Load libraries ----
library(sf)
library(tidyverse)
library(patchwork)
## The grid classifier is an nnet multinomial; loading the namespace registers its predict() method
loadNamespace("nnet")
ggplot2::theme_set(cowplot::theme_cowplot())
source("Scripts/spOcc_fns.R")

# Configuration ----
## Written by the grid land-cover script: cells, the grid's land-cover map, surveyed points, feature library, and the fitted grid classifier with its settings
Grid_gpkg <- "Derived/Geospatial/Grid_landcover.gpkg"
Grid_inputs_rds <- "Derived/Excels/Grid_landcover/Grid_scenario_inputs.rds"
## Survey years (for the canopy-map year of each farm), the silvopasture canopy and forest within 300 m of the surveyed rows, and their 1.5 km covariates, to check the recomputed covariates at the surveyed points
Lsm_path <- "../Farm_diversity/Derived/Excels/Event_covs_lsm.csv"
Ssp_canopy_csv <- "Derived/Excels/Model_inputs/Ssp_canopy_by_survey.csv"
Fit_covs_path <- "Derived/Excels/Model_inputs/Scale_of_effect_fit_covs.csv"
## National woody canopy cover (percent) and height (decimetres) maps; each farm uses the year nearest its latest survey
National_dir <- "../Geospatial_data/Environmental"
Raster_years <- c(2013, 2014, 2016, 2017, 2019, 2022, 2024)
Cover_radius_m <- 1500
Ring_inner_m <- 50

## Farms to run (start with two, user 2026-11-28): one of median grid size and mostly pasture, one larger with much dispersed-tree canopy
Scenario_farms <- c("AD-M-LCA1", "MB-M-LP2")
## Steps in canopy-weighted silvopasture over the farm grid (percentage points), allocation replicates per farm and the seed of the first
Steps_pts <- c(5, 10, 15)
N_alloc <- 20
Alloc_seed <- 20261128
Scale_feature_size <- TRUE
## Live-fence buffer half-widths (m) and canopy weights by type, untyped lines as T; keep equal to Fence_buffer_m in Farm_diversity's land-cover extraction and Fence_weights in the silvopasture-canopy script
Fence_half_width_m <- c(S = 2, T = 5, F = 7)
Fence_weights <- c(S = 0.3, T = 0.7, F = 1)
Crown_radius_m <- 4
## A type's budget counts as met within this canopy area (m2)
Canopy_tol_m2 <- 5

Out_dir <- "Derived/Rdata/Grid_scenarios"
Cell_covs_rds <- file.path(Out_dir, "Grid_scenario_cells.rds")
Features_gpkg <- file.path(Out_dir, "Grid_scenario_features_rep1.gpkg")
Map_coefs_csv <- "Derived/Excels/Grid_landcover/Grid_map_canopy_by_class.csv"
Fig_dir <- "Figures/Grid_scenarios"
Label_cols <- c(Pasture = "#f0e442", `Live fence` = "#e69f00", `Dispersed trees` = "#66bb6a", Forest = "#1b5e20")
Habitat_labels <- c(Pastizales = "Pasture", Live_fence = "Live fence", Dispersed_trees = "Dispersed trees", Bosque = "Forest")
dir.create(Out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(Fig_dir, showWarnings = FALSE)

# Functions ----
## Areas (m2) of the polygons inside each window (one row per window id), by a grouping column, as a wide table
window_areas <- function(windows, polys, group_col) {
  st_intersection(windows, polys) |>
    mutate(M2 = as.numeric(st_area(geometry))) |>
    st_drop_geometry() |>
    summarise(M2 = sum(M2), .by = c(Window, all_of(group_col))) |>
    pivot_wider(names_from = all_of(group_col), values_from = M2, values_fill = 0)
}

## Polygon parts of a geometry set as one geometry (intersections and differences can return collections, lines or empty parts)
polys_only <- function(g) {
  g <- g[!st_is_empty(g)]
  if (any(st_geometry_type(g) == "GEOMETRYCOLLECTION")) g <- st_collection_extract(g, "POLYGON")
  g <- g[st_dimension(g) == 2]
  if (length(g) == 0) st_sfc(st_polygon(), crs = st_crs(g)) else st_union(g)
}
## Empty table of added pieces
no_pieces <- \(crs) st_sf(tibble(Type = character(), Canopy_weight = numeric(), Canopy_m2 = numeric()), geometry = st_sfc(crs = crs))

## Map canopy cover share (0-1) and cover times height (m) summed over discs of the given radii around points, from one year's national maps (coverage-weighted sums and cell counts, as in the scale-of-effect script)
map_disc_sums <- function(points, radii, raster_year) {
  pts <- terra::vect(st_transform(points, 4326))
  window <- terra::buffer(pts, max(radii) + 500)
  cover_r <- terra::crop(terra::rast(file.path(National_dir, sprintf("WVCC/Colombia_WVCC_%d_50km.tif", raster_year))), window, snap = "out") / 100
  height_r <- terra::crop(terra::rast(file.path(National_dir, sprintf("WVCH/Colombia_WVCH_%d_50km.tif", raster_year))), window, snap = "out") / 10
  layers <- terra::rast(list(Cover = cover_r, Cover_height = cover_r * height_r))
  map(radii, \(radius) exactextractr::exact_extract(layers, st_as_sf(terra::buffer(pts, width = radius)), c("sum", "count"), progress = FALSE) |>
        select(starts_with("sum."), count = count.Cover) |>
        mutate(Window = points$Window, Radius_m = radius)) |>
    list_rbind()
}

## A library feature moved to an anchor point: rotated about its centroid by angle (radians) and scaled linearly by scale
move_feature <- function(geom, anchor_xy, angle, scale) {
  centre <- st_coordinates(st_centroid(geom))[1, 1:2]
  rotation <- matrix(c(cos(angle), sin(angle), -sin(angle), cos(angle)), 2, 2)
  st_sfc((geom[[1]] - centre) * rotation * scale + anchor_xy, crs = st_crs(geom))
}

## Draws one feature of a type at a random point of the available pasture and clips it to that pasture; the feature is shrunk (stand area or fence length) when its clipped canopy exceeds the remaining budget. Returns NULL when the pasture is used up
draw_feature <- function(type, avail, remaining_m2, stand_lib, fence_lib, size_ratio) {
  anchor <- st_sample(avail, 1)
  if (length(anchor) == 0) return(NULL)
  anchor_xy <- st_coordinates(anchor)[1, 1:2]
  angle <- runif(1, 0, 2 * pi)
  if (type == "Stand") {
    lib <- stand_lib[sample.int(nrow(stand_lib), 1), ]
    weight <- lib$Canopy_weight
    make <- \(f) move_feature(st_geometry(lib), anchor_xy, angle, sqrt(size_ratio * f))
  } else {
    lib <- fence_lib[sample.int(nrow(fence_lib), 1), ]
    fence_type <- if (lib$Type == "Untyped") "T" else lib$Type
    weight <- Fence_weights[[fence_type]]
    make <- \(f) st_buffer(move_feature(st_geometry(lib), anchor_xy, angle, sqrt(size_ratio) * f), Fence_half_width_m[[fence_type]])
  }
  clip <- \(f) polys_only(st_intersection(make(f), avail))
  piece <- clip(1)
  canopy <- as.numeric(st_area(piece)) * weight
  ## Stands shrink by area, fences by length (their width is fixed), so in both the canopy scales about linearly with f; two passes reach the budget closely enough
  f <- 1
  for (pass in 1:2) if (canopy > remaining_m2 + Canopy_tol_m2) {
    f <- f * remaining_m2 / canopy
    piece <- clip(f)
    canopy <- as.numeric(st_area(piece)) * weight
  }
  if (canopy == 0) return(no_pieces(st_crs(avail)))
  st_sf(tibble(Type = if (type == "Stand") "Stand" else paste0("Fence_", fence_type), Canopy_weight = weight, Canopy_m2 = canopy), geometry = piece)
}

## Isolated-tree crowns at random points of the available pasture until their canopy meets the budget (each crown clipped to the pasture; overlaps between new crowns are ignored, a few square metres)
draw_crowns <- function(avail, remaining_m2) {
  n <- ceiling(1.2 * remaining_m2 / (pi * Crown_radius_m^2)) + 5
  crowns <- st_sf(geometry = st_buffer(st_sample(avail, n), Crown_radius_m)) |>
    st_intersection(avail)
  crowns <- crowns[st_dimension(crowns) == 2 & !st_is_empty(crowns), ] |>
    mutate(Canopy_m2 = as.numeric(st_area(geometry)))
  crowns <- crowns[seq_len(min(nrow(crowns), which(cumsum(crowns$Canopy_m2) >= remaining_m2 - Canopy_tol_m2)[1], na.rm = TRUE)), ]
  mutate(crowns, Type = "Crown", Canopy_weight = 1) |> select(Type, Canopy_weight, Canopy_m2)
}

## One allocation replicate on one farm: features added type by type to each step's budget, with the map of added pieces recorded at each step
allocate_replicate <- function(farm, seed) {
  set.seed(seed)
  avail <- Farm_pasture[[farm]]
  grid_m2 <- Farm_info$Grid_m2[Farm_info$Farm == farm]
  ratio <- if (Scale_feature_size) Farm_info$Size_ratio[Farm_info$Farm == farm] else 1
  pieces <- no_pieces(st_crs(avail))
  exhausted <- FALSE
  steps <- list()
  for (step in Steps_pts) {
    for (type in names(Type_mix)) {
      budget <- step / 100 * grid_m2 * Type_mix[[type]]
      added <- \() sum(pieces$Canopy_m2[str_detect(pieces$Type, paste0("^", if (type == "Fence") "Fence_" else type))])
      while (!exhausted && budget - added() > Canopy_tol_m2) {
        new <- if (type == "Crown") draw_crowns(avail, budget - added()) else draw_feature(type, avail, budget - added(), Lib_stands, Lib_fences, ratio)
        if (is.null(new) || sum(as.numeric(st_area(avail))) < 1) { exhausted <- TRUE; break }
        if (nrow(new) == 0) next
        pieces <- bind_rows(pieces, new)
        avail <- polys_only(st_difference(avail, st_union(st_geometry(new))))
        if (type == "Crown") break
      }
    }
    steps[[as.character(step)]] <- mutate(pieces, Step = step, Exhausted = exhausted)
  }
  steps
}

## Cell covariates after an edit: baseline shares, proximities and window sums plus the added pieces, then the grid classifier's probabilities
recompute_cells <- function(base, pieces, windows) {
  if (nrow(pieces) == 0) return(base)
  pieces <- mutate(pieces, Class = case_when(Type == "Stand" ~ "Stand", Type == "Crown" ~ "Crown", .default = "Fence"), Window = NULL)
  cell_add <- st_intersection(select(windows$Cell, Window), pieces) |>
    mutate(M2 = as.numeric(st_area(geometry))) |>
    st_drop_geometry() |>
    summarise(Lf_m2 = sum(M2 * (Class == "Fence")), Dt_m2 = sum(M2 * (Class != "Fence")), Dt_cw_m2 = sum(M2 * (Class != "Fence") * Canopy_weight), All_m2 = sum(M2), .by = Window)
  cw_in <- \(w) st_intersection(select(w, Window), pieces) |> mutate(Cw = as.numeric(st_area(geometry)) * Canopy_weight) |> st_drop_geometry() |> summarise(Cw = sum(Cw), .by = Window)
  ## Change in map cover and cover times height within the 1.5 km ring, per piece class (stands by their canopy density)
  map_add <- \(w) st_intersection(select(w, Window), pieces) |>
    mutate(M2 = as.numeric(st_area(geometry)), D_c = M2 * case_when(Class == "Stand" ~ Canopy_weight * Map_b$Cover[["Stand_canopy"]] + (1 - Canopy_weight) * Map_b$Cover[["Stand_open"]], Class == "Crown" ~ Map_b$Cover[["Crown"]], .default = Map_b$Cover[paste0("Lf_", str_remove(Type, "Fence_"))]) - M2 * Map_b$Cover[["Pasture"]],
           D_ch = M2 * case_when(Class == "Stand" ~ Canopy_weight * Map_b$Cover_height[["Stand_canopy"]] + (1 - Canopy_weight) * Map_b$Cover_height[["Stand_open"]], Class == "Crown" ~ Map_b$Cover_height[["Crown"]], .default = Map_b$Cover_height[paste0("Lf_", str_remove(Type, "Fence_"))]) - M2 * Map_b$Cover_height[["Pasture"]]) |>
    st_drop_geometry() |>
    summarise(D_c = sum(D_c), D_ch = sum(D_ch), .by = Window)
  ring_add <- full_join(map_add(windows$Outer), map_add(windows$Disc), by = "Window", suffix = c("", "_in")) |>
    mutate(across(everything(), \(x) replace_na(x, 0)), D_c = D_c - D_c_in, D_ch = D_ch - D_ch_in)
  dist_to <- \(cls) { g <- st_union(filter(pieces, Class %in% cls)); if (length(g) == 0 || st_is_empty(g)) rep(Inf, nrow(base)) else as.numeric(st_distance(windows$Centre, g)) }
  out <- base |>
    left_join(cell_add, by = "Window") |>
    left_join(rename(cw_in(windows$B300), Cw300 = Cw), by = "Window") |>
    left_join(rename(cw_in(windows$Disc), Cw50 = Cw), by = "Window") |>
    left_join(select(ring_add, Window, D_c, D_ch), by = "Window") |>
    mutate(across(c(Lf_m2, Dt_m2, Dt_cw_m2, All_m2, Cw300, Cw50, D_c, D_ch), \(x) replace_na(x, 0)),
           Lf_50 = Lf_50 + 100 * Lf_m2 / Dig_m2, Dt_area_50 = Dt_area_50 + 100 * Dt_m2 / Dig_m2, Dt_cw_50 = Dt_cw_50 + 100 * Dt_cw_m2 / Dig_m2, Pasture_50 = Pasture_50 - 100 * All_m2 / Dig_m2,
           Dist_lf = pmin(Dist_lf, dist_to("Fence"), Inputs$Centre_cap_m), Dist_dt = pmin(Dist_dt, dist_to(c("Stand", "Crown")), Inputs$Centre_cap_m),
           Cw_m2_300 = Cw_m2_300 + Cw300, Cw_m2_50 = Cw_m2_50 + Cw50, Ssp_cw = 100 * Cw_m2_300 / Dig_m2_300, Ssp_cw_ring = 100 * (Cw_m2_300 - Cw_m2_50) / (Dig_m2_300 - Dig_m2_50),
           Map_c = Map_c + D_c / Ring_m2, Map_ch = Map_ch + D_ch / Ring_m2, Cover_h1500 = 100 * Map_c, Height_h1500 = Map_ch / Map_c) |>
    select(all_of(names(base)))
  classify(out)
}

## Grid classifier probabilities and most likely label of each cell
classify <- function(cells) {
  probs <- predict(Inputs$Classifier, newdata = data.frame(classifier_inputs(cells, Inputs$Features, Inputs$Iss_canopy_weight, Inputs$Prox_scale_m)), type = "probs")[, Inputs$Habitats, drop = FALSE]
  cells |>
    select(-any_of(c(paste0("P_", Inputs$Habitats), "Label"))) |>
    bind_cols(as_tibble(probs) |> rename_with(\(x) paste0("P_", x))) |>
    mutate(Label = factor(Inputs$Habitats[max.col(probs, ties.method = "first")], levels = Inputs$Habitats))
}

# Load data ----
Inputs <- readRDS(Grid_inputs_rds)
## One geometry-column name across layers, so area and intersection steps can name it
read_layer <- \(layer) { x <- st_read(Grid_gpkg, layer, quiet = TRUE); st_geometry(x) <- "geometry"; x }
Cells <- read_layer("cells")
Grid_lc <- read_layer("grid_lc")
Points <- read_layer("points")
Lib_stands <- read_layer("stand_library")
Lib_fences <- read_layer("fence_library")
stopifnot(all(Scenario_farms %in% Cells$Farm))
Ring_m2 <- pi * (Cover_radius_m^2 - Ring_inner_m^2)

## Each farm's grid area and feature-size ratio (its cell count over the median farm's), and the canopy-map year nearest its latest survey
Survey_years <- read_csv(Lsm_path, col_types = cols(Id_survey = "c", Year_grp = "c", Season = "c"))
Farm_info <- st_drop_geometry(Cells) |>
  count(Farm, name = "N_cells") |>
  mutate(Grid_m2 = N_cells * Inputs$Hex_area_m2, Size_ratio = N_cells / median(N_cells)) |>
  left_join(inner_join(st_drop_geometry(Points), distinct(Survey_years, Id_survey, Year), by = "Id_survey") |> summarise(Last_year = max(Year), .by = Farm), by = "Farm", relationship = "one-to-one") |>
  mutate(Raster_year = map_dbl(Last_year, \(y) Raster_years[which.min(abs(Raster_years - y))]))
stopifnot(!anyNA(Farm_info$Raster_year))

## Mix of added canopy by type: the grid's silvopasture canopy without intensive silvopasture
Type_mix <- Inputs$Ssp_mix |>
  filter(Type != "Intensive silvopasture") |>
  mutate(Key = case_match(Type, "Dispersed-tree stand" ~ "Stand", "Live fence" ~ "Fence", "Isolated-tree crowns" ~ "Crown"), Share = Canopy_ha / sum(Canopy_ha)) |>
  select(Key, Share) |>
  deframe()
stopifnot(setequal(names(Type_mix), c("Stand", "Fence", "Crown")))
Type_mix <- Type_mix[c("Stand", "Fence", "Crown")]
print(round(Type_mix, 3))

# Map canopy by land-cover class ----
## Digitized area of each class in every grid cell: live fences by canopy weight (shrub, tree or forest-remnant fence), dispersed-tree stands split into canopy and open ground by their density, crowns, intensive silvopasture and forage banks together
Lc_class <- Grid_lc |>
  mutate(Class = case_when(lc_typ2 == "forest" ~ "Forest", lc_typ2 == "intpast" ~ "Pasture", lc_typ == "livefence" ~ paste0("Lf_", names(Fence_weights)[map_int(Canopy_weight, \(w) which.min(abs(Fence_weights - w)))]),
                           lc_typ == "distrees" & Crown ~ "Crown", lc_typ == "distrees" ~ "Stand", lc_typ %in% c("silvopast", "forbanks") ~ "Iss", .default = "Other"))
Cell_pieces <- st_intersection(select(Cells, Window = Cell), select(Lc_class, Class, Canopy_weight)) |>
  mutate(M2 = as.numeric(st_area(geometry))) |>
  st_drop_geometry()
Cell_class <- bind_rows(filter(Cell_pieces, Class != "Stand"), filter(Cell_pieces, Class == "Stand") |> mutate(Class = "Stand_canopy", M2 = M2 * Canopy_weight), filter(Cell_pieces, Class == "Stand") |> mutate(Class = "Stand_open", M2 = M2 * (1 - Canopy_weight))) |>
  summarise(M2 = sum(M2), .by = c(Window, Class)) |>
  pivot_wider(names_from = Class, values_from = M2, values_fill = 0)
## Mean map cover and cover times height over each cell, from its farm's map year
Cell_map <- Cells |>
  select(Window = Cell, Farm) |>
  left_join(select(Farm_info, Farm, Raster_year), by = "Farm") |>
  group_split(Raster_year) |>
  map(\(cells) {
    year <- cells$Raster_year[1]
    cover_r <- terra::rast(file.path(National_dir, sprintf("WVCC/Colombia_WVCC_%d_50km.tif", year))) / 100
    height_r <- terra::rast(file.path(National_dir, sprintf("WVCH/Colombia_WVCH_%d_50km.tif", year))) / 10
    cells_ll <- st_transform(cells, 4326)
    win <- terra::ext(terra::vect(cells_ll)) + 0.01
    cover_w <- terra::crop(cover_r, win, snap = "out")
    layers <- terra::rast(list(Cover = cover_w, Cover_height = cover_w * terra::crop(height_r, win, snap = "out")))
    exactextractr::exact_extract(layers, cells_ll, "mean", progress = FALSE) |> mutate(Window = cells$Window)
  }) |>
  list_rbind() |>
  rename(Cover = mean.Cover, Cover_height = mean.Cover_height)
## No-intercept least squares of cell map values on class shares of the cell: the coefficient of a class is the map cover (or cover times height) per unit of its area
Map_data <- inner_join(Cell_map, Cell_class, by = "Window") |> mutate(across(-c(Window, Cover, Cover_height), \(x) x / Inputs$Hex_area_m2))
Map_terms <- setdiff(names(Cell_class), "Window")
Map_fits <- map(c(Cover = "Cover", Cover_height = "Cover_height"), \(y) lm(reformulate(c("0", Map_terms), y), data = Map_data))
Map_b <- map(Map_fits, coef)
Map_coefs <- imap(Map_fits, \(fit, y) broom::tidy(fit) |> mutate(Response = y)) |>
  list_rbind() |>
  left_join(tibble(term = Map_terms, Cell_ha = colSums(Map_data[Map_terms]) * Inputs$Hex_area_m2 / 1e4), by = "term") |>
  select(Response, Class = term, Estimate = estimate, SE = std.error, Cell_ha) |>
  mutate(across(c(Estimate, SE), \(x) round(x, 3)), Cell_ha = round(Cell_ha, 1)) |>
  arrange(Response, Class)
write_csv(Map_coefs, Map_coefs_csv)
print(Map_coefs, n = 30)
stopifnot(all(c("Pasture", "Stand_canopy", "Stand_open", "Crown", "Lf_S", "Lf_T", "Lf_F") %in% names(Map_b$Cover)))

# Baseline covariates at cell centres ----
## Windows around every cell centre of the scenario farms: the cell, the 50 m disc, the 300 m buffer and the 1.5 km disc
Farm_cells <- filter(Cells, Farm %in% Scenario_farms) |> mutate(Window = Cell)
make_windows <- \(cells) { centre <- st_centroid(st_geometry(cells)); list(Centre = centre, Cell = select(cells, Window), Disc = st_sf(Window = cells$Window, geometry = st_buffer(centre, Inputs$Disc_m)),
                                                                       B300 = st_sf(Window = cells$Window, geometry = st_buffer(centre, Inputs$Buffer_m)), Outer = st_sf(Window = cells$Window, geometry = st_buffer(centre, Cover_radius_m))) }
Windows <- map(set_names(Scenario_farms), \(farm) make_windows(filter(Farm_cells, Farm == farm)))
## Digitized and canopy-weighted area within 300 m and 50 m, and forest within 300 m (percent of the digitized area, as the landscape metrics are)
buffer_sums <- \(w) st_intersection(select(w, Window), select(Grid_lc, lc_typ2, Canopy_weight)) |>
  mutate(M2 = as.numeric(st_area(geometry))) |>
  st_drop_geometry() |>
  summarise(Dig = sum(M2), Cw = sum(M2 * Canopy_weight), Forest = sum(M2 * (lc_typ2 == "forest")), .by = Window)
Base <- imap(Windows, \(w, farm) {
  year <- Farm_info$Raster_year[Farm_info$Farm == farm]
  map_sums <- map_disc_sums(st_sf(Window = w$Cell$Window, geometry = w$Centre), c(Ring_inner_m, Cover_radius_m), year) |>
    summarise(Map_c = (sum.Cover[Radius_m == Cover_radius_m] - sum.Cover[Radius_m == Ring_inner_m]) / (count[Radius_m == Cover_radius_m] - count[Radius_m == Ring_inner_m]),
              Map_ch = (sum.Cover_height[Radius_m == Cover_radius_m] - sum.Cover_height[Radius_m == Ring_inner_m]) / (count[Radius_m == Cover_radius_m] - count[Radius_m == Ring_inner_m]), .by = Window)
  st_drop_geometry(filter(Farm_cells, Farm == farm)) |>
    mutate(Dig_m2 = Digitized_pct / 100 * Inputs$Hex_area_m2, Masked = Other_50 >= Inputs$Mask_other_pct) |>
    left_join(rename(buffer_sums(w$B300), Dig_m2_300 = Dig, Cw_m2_300 = Cw, Forest_m2_300 = Forest), by = "Window") |>
    left_join(rename(buffer_sums(w$Disc), Dig_m2_50 = Dig, Cw_m2_50 = Cw) |> select(-Forest), by = "Window") |>
    left_join(map_sums, by = "Window") |>
    mutate(Ssp_cw = 100 * Cw_m2_300 / Dig_m2_300, Ssp_cw_ring = 100 * (Cw_m2_300 - Cw_m2_50) / (Dig_m2_300 - Dig_m2_50), Forest_300 = 100 * Forest_m2_300 / Dig_m2_300,
           Cover_h1500 = 100 * Map_c, Height_h1500 = Map_ch / Map_c) |>
    select(Window, Cell, Farm, Masked, Dig_m2, Pasture_50, Forest_50, Lf_50, Dt_area_50, Dt_cw_50, Iss_50, Forbank_50, Other_50, Dist_lf, Dist_dt, Dist_forest,
           Dig_m2_300, Cw_m2_300, Dig_m2_50, Cw_m2_50, Ssp_cw, Ssp_cw_ring, Forest_300, Map_c, Map_ch, Cover_h1500, Height_h1500) |>
    classify()
})
## Share of the 300 m buffer around each cell centre that is digitized: buffers of edge cells reach past the digitized land cover, so their shares rest on less ground
print(map(Base, \(b) summary(round(100 * b$Dig_m2_300 / (pi * Inputs$Buffer_m^2)))))
## Check: the grid classifier's labels and probabilities reproduce the grid script's
walk(Base, \(b) stopifnot(max(abs(as.matrix(b[paste0("P_", Inputs$Habitats)]) - as.matrix(st_drop_geometry(Cells)[match(b$Cell, Cells$Cell), paste0("P_", Inputs$Habitats)]))) < 1e-3))

## Check at the surveyed points of the scenario farms: the same computations at the point reproduce its silvopasture canopy and forest within 300 m (rows from the layer the grid uses there) and its 1.5 km cover and height (rows in the farm's map year)
Pts <- filter(Points, Farm %in% Scenario_farms) |> mutate(Window = Id_survey)
Pt_windows <- list(B300 = st_sf(Window = Pts$Window, geometry = st_buffer(st_geometry(Pts), Inputs$Buffer_m)))
Pt_layer <- Cells$Grid_layer[st_nearest_feature(Pts, Cells)]
Pt_check <- st_drop_geometry(Pts) |>
  mutate(Grid_layer = Pt_layer) |>
  left_join(buffer_sums(Pt_windows$B300) |> mutate(Ssp_cw_grid = 100 * Cw / Dig, Forest_grid = 100 * Forest / Dig) |> select(Window, Ssp_cw_grid, Forest_grid), by = "Window") |>
  inner_join(read_csv(Ssp_canopy_csv, col_types = cols(Id_survey = "c", Year_grp = "c")) |> select(Id_survey, Year_grp, Ssp_cw, Lc_layer), by = "Id_survey", relationship = "one-to-many") |>
  filter(Lc_layer == Grid_layer) |>
  left_join(Survey_years |> distinct(Id_survey, Year_grp, forest), by = c("Id_survey", "Year_grp"), relationship = "many-to-many") |>
  distinct()
cat("Surveyed points, grid map against the model's values: silvopasture canopy within 300 m, mean absolute difference", round(mean(abs(Pt_check$Ssp_cw_grid - Pt_check$Ssp_cw)), 2), "points, r =", round(cor(Pt_check$Ssp_cw_grid, Pt_check$Ssp_cw), 3),
    "; forest within 300 m", round(mean(abs(Pt_check$Forest_grid - Pt_check$forest), na.rm = TRUE), 2), "points, r =", round(cor(Pt_check$Forest_grid, Pt_check$forest, use = "complete.obs"), 3), "(", n_distinct(Pt_check$Id_survey), "points )\n")
Pt_map <- imap(split(Pts, Pts$Farm), \(p, farm) map_disc_sums(p, c(Ring_inner_m, Cover_radius_m), Farm_info$Raster_year[Farm_info$Farm == farm]) |>
  summarise(Cover_grid = 100 * (sum.Cover[Radius_m == Cover_radius_m] - sum.Cover[Radius_m == Ring_inner_m]) / (count[Radius_m == Cover_radius_m] - count[Radius_m == Ring_inner_m]),
            Height_grid = (sum.Cover_height[Radius_m == Cover_radius_m] - sum.Cover_height[Radius_m == Ring_inner_m]) / (sum.Cover[Radius_m == Cover_radius_m] - sum.Cover[Radius_m == Ring_inner_m]), .by = Window) |>
  mutate(Raster_year = Farm_info$Raster_year[Farm_info$Farm == farm])) |>
  list_rbind()
Pt_map_check <- read_csv(Fit_covs_path, col_types = cols(Id_survey = "c", Year_grp = "c", Season = "c")) |>
  filter(Radius_m == Cover_radius_m) |>
  left_join(summarise(Survey_years, Year = max(Year), .by = c(Id_survey, Year_grp, Season)), by = c("Id_survey", "Year_grp", "Season"), relationship = "one-to-one") |>
  mutate(Raster_year = map_dbl(Year, \(y) Raster_years[which.min(abs(Raster_years - y))])) |>
  inner_join(Pt_map, by = c(Id_survey = "Window", "Raster_year"))
cat("Surveyed points in the farm's map year (", nrow(Pt_map_check), "rows ): 1.5 km cover, maximum absolute difference", round(max(abs(Pt_map_check$Cover_grid - Pt_map_check$Cover_pct)), 3), "points; height", round(max(abs(Pt_map_check$Height_grid - Pt_map_check$Height_m)), 3), "m\n")

# Allocation ----
## Pasture open to additions: the digitized pasture of each farm's unmasked cells
Farm_pasture <- map(set_names(Scenario_farms), \(farm) {
  unmasked <- st_union(filter(Farm_cells, Farm == farm, Other_50 < Inputs$Mask_other_pct))
  st_intersection(st_geometry(filter(Grid_lc, lc_typ2 == "intpast")), unmasked) |> st_collection_extract("POLYGON") |> st_union()
})
print(mutate(filter(Farm_info, Farm %in% Scenario_farms), Pasture_ha = map_dbl(Farm, \(f) as.numeric(st_area(Farm_pasture[[f]])) / 1e4), Grid_ha = Grid_m2 / 1e4))
Alloc <- expand_grid(Farm = Scenario_farms, Rep = seq_len(N_alloc)) |>
  mutate(Steps = map2(Farm, Rep, \(farm, rep) allocate_replicate(farm, Alloc_seed + 1000 * match(farm, Scenario_farms) + rep), .progress = TRUE))

# Recompute the covariates ----
Scenario_cells <- Alloc |>
  mutate(Cells = map2(Farm, Steps, \(farm, steps) imap(steps, \(pieces, step) recompute_cells(Base[[farm]], pieces, Windows[[farm]]) |> mutate(Step = as.numeric(step))) |> list_rbind(), .progress = TRUE)) |>
  select(Rep, Cells) |>
  unnest(Cells) |>
  bind_rows(list_rbind(map(Base, \(b) mutate(b, Step = 0))) |> cross_join(tibble(Rep = seq_len(N_alloc)))) |>
  arrange(Farm, Rep, Step, Cell)
Feature_summary <- Alloc |>
  mutate(Summary = map(Steps, \(steps) imap(steps, \(p, step) mutate(p, M2 = as.numeric(st_area(geometry))) |> st_drop_geometry() |> summarise(Area_ha = sum(M2) / 1e4, Canopy_ha = sum(Canopy_m2) / 1e4, N = n(), .by = Type) |> mutate(Step = as.numeric(step), Exhausted = p$Exhausted[1])) |> list_rbind())) |>
  select(Farm, Rep, Summary) |>
  unnest(Summary)
saveRDS(list(Cells = Scenario_cells, Features = Feature_summary, Farm_info = Farm_info, Type_mix = Type_mix, Map_coefs = Map_coefs, Settings = list(Steps_pts = Steps_pts, N_alloc = N_alloc, Alloc_seed = Alloc_seed, Scale_feature_size = Scale_feature_size)), Cell_covs_rds)
## Added features of the first replicate at every step (steps are nested, so each step's set contains the previous one's), for maps; the highest step also goes to Google Earth
Rep1 <- filter(Alloc, Rep == 1) |> mutate(Pieces = map2(Farm, Steps, \(farm, steps) imap(steps, \(p, step) mutate(p, Farm = farm, Step = as.numeric(step))) |> bind_rows())) |> pull(Pieces) |> bind_rows()
unlink(Features_gpkg)
st_write(filter(Rep1, Step == max(Steps_pts)) |> select(-Step), Features_gpkg, quiet = TRUE)

# Figures ----
## Per farm, two figures: the digitized land cover with the added features at baseline and each step (first replicate), and the grid classifier's cell labels before and at the highest step
Added_cols <- c(`Dispersed-tree stand` = "#00b050", `Live fence` = "#d55e00", `Isolated-tree crown` = "#7b3294")
Existing_cols <- c(Pasture = "#f7f1b5", Forest = "#1b5e20", `Dispersed trees` = "#a5d6a7", `Live fence` = "#f3c27a", Other = "grey80")
feature_steps_map <- function(farm) {
  cells_sf <- filter(Farm_cells, Farm == farm) |> select(Cell)
  existing <- Lc_class |>
    st_intersection(st_union(cells_sf)) |>
    mutate(Existing = factor(case_when(Class == "Forest" ~ "Forest", Class == "Pasture" ~ "Pasture", str_starts(Class, "Lf_") ~ "Live fence", Class %in% c("Stand", "Crown", "Iss") ~ "Dispersed trees", .default = "Other"), levels = names(Existing_cols)))
  pieces <- filter(Rep1, Farm == farm) |> mutate(Added = factor(case_when(Type == "Stand" ~ "Dispersed-tree stand", Type == "Crown" ~ "Isolated-tree crown", .default = "Live fence"), levels = names(Added_cols)))
  panels <- map(c(0, Steps_pts), \(step) {
    ggplot() +
      geom_sf(data = existing, aes(fill = Existing), colour = NA) +
      scale_fill_manual(values = Existing_cols, drop = FALSE, name = "Existing land cover") +
      ggnewscale::new_scale_fill() +
      geom_sf(data = filter(pieces, Step == step), aes(fill = Added), colour = "black", linewidth = 0.05) +
      scale_fill_manual(values = Added_cols, drop = FALSE, name = "Added") +
      geom_sf(data = st_union(cells_sf), fill = NA, colour = "grey40", linewidth = 0.3) +
      labs(title = if (step == 0) "Baseline" else sprintf("+%d points", step)) +
      theme_void()
  })
  wrap_plots(panels, nrow = 1) + plot_layout(guides = "collect") + plot_annotation(title = farm, subtitle = "Silvopasture canopy added over the farm grid (percentage points)")
}
label_steps_map <- function(farm) {
  cells_sf <- filter(Farm_cells, Farm == farm) |> select(Cell)
  label_map <- \(step, title) left_join(cells_sf, filter(Scenario_cells, Farm == farm, Rep == 1, Step == step) |> select(Cell, Label), by = "Cell") |>
    mutate(Label = factor(Habitat_labels[as.character(Label)], levels = Habitat_labels)) |>
    ggplot() + geom_sf(aes(fill = Label), colour = "white", linewidth = 0.1) +
    scale_fill_manual(values = Label_cols, drop = FALSE) + labs(title = title, fill = "Cell label") + theme_void()
  label_map(0, "a) Baseline") + label_map(max(Steps_pts), sprintf("b) +%d points of silvopasture canopy", max(Steps_pts))) + plot_layout(ncol = 2, guides = "collect") + plot_annotation(title = farm)
}
walk(Scenario_farms, \(farm) {
  p <- feature_steps_map(farm)
  ggsave(file.path(Fig_dir, sprintf("Grid_scenario_features_%s.png", farm)), p, width = 14, height = 4.5, dpi = 200, bg = "white")
  print(p)
  p <- label_steps_map(farm)
  ggsave(file.path(Fig_dir, sprintf("Grid_scenario_labels_%s.png", farm)), p, width = 9, height = 4.5, dpi = 200, bg = "white")
  print(p)
})

## Covariates of the unmasked cells by step: mean over cells, then median and 90% range over replicates
Step_summary <- Scenario_cells |>
  filter(!Masked) |>
  summarise(across(c(Ssp_cw, Ssp_cw_ring, Cover_h1500, Height_h1500, starts_with("P_")), mean), .by = c(Farm, Rep, Step)) |>
  pivot_longer(-c(Farm, Rep, Step), names_to = "Covariate") |>
  summarise(Median = median(value), Lo = quantile(value, 0.05), Hi = quantile(value, 0.95), .by = c(Farm, Step, Covariate)) |>
  mutate(Covariate = recode(Covariate, Ssp_cw = "Silvopasture canopy within 300 m (%)", Ssp_cw_ring = "Silvopasture canopy, 50-300 m ring (%)", Cover_h1500 = "Canopy cover within 1.5 km (%)", Height_h1500 = "Canopy height within 1.5 km (m)",
                            !!!set_names(paste("Mean probability:", Habitat_labels), paste0("P_", names(Habitat_labels)))))
## One row of four panels each: the landscape covariates, and the cells' mean habitat probabilities from the grid classifier
walk(list(covariates = FALSE, probabilities = TRUE), \(is_prob) {
  p <- ggplot(filter(Step_summary, str_detect(Covariate, "^Mean probability") == is_prob), aes(Step, Median, colour = Farm)) +
    geom_pointrange(aes(ymin = Lo, ymax = Hi), position = position_dodge(width = 1.5), size = 0.3) +
    geom_line(position = position_dodge(width = 1.5)) +
    facet_wrap(~ Covariate, scales = "free_y", nrow = 1) +
    labs(x = "Silvopasture canopy added over the farm grid (percentage points)", y = "Mean over unmasked cells") +
    theme(strip.text = element_text(size = 8), legend.position = "bottom")
  ggsave(file.path(Fig_dir, sprintf("Grid_scenario_%s_by_step.png", if (is_prob) "probabilities" else "covariates")), p, width = 12, height = 3.5, dpi = 200, bg = "white")
  print(p)
})

# Report ----
cat("Features added per replicate (median over replicates), by farm, step and type:\n")
print(summarise(Feature_summary, across(c(Area_ha, Canopy_ha, N), median), Exhausted = mean(Exhausted), .by = c(Farm, Step, Type)) |> arrange(Farm, Step, Type), n = 40)
cat("Achieved canopy added over the farm grid (percentage points), median over replicates:\n")
print(Feature_summary |> summarise(Canopy_ha = sum(Canopy_ha), .by = c(Farm, Rep, Step)) |> left_join(select(Farm_info, Farm, Grid_m2), by = "Farm") |> summarise(Achieved_pts = median(100 * Canopy_ha * 1e4 / Grid_m2), .by = c(Farm, Step)))
cat("Share of unmasked cells by most likely label, mean over replicates:\n")
print(Scenario_cells |> filter(!Masked) |> count(Farm, Rep, Step, Label) |> mutate(Pct = 100 * n / sum(n), .by = c(Farm, Rep, Step)) |> summarise(Pct = round(mean(Pct), 1), .by = c(Farm, Step, Label)) |> pivot_wider(names_from = Label, values_from = Pct, values_fill = 0) |> arrange(Farm, Step))
## Interpolation: unmasked cells whose silvopasture canopy within 300 m lies above the surveyed rows' 95th percentile or maximum
Ssp_obs <- read_csv(Ssp_canopy_csv, col_types = cols(Id_survey = "c", Year_grp = "c"))$Ssp_cw
cat("Unmasked cells above the surveyed 95th percentile (", round(quantile(Ssp_obs, 0.95), 1), "%) and maximum (", round(max(Ssp_obs), 1), "%) of silvopasture canopy within 300 m, mean over replicates:\n")
print(Scenario_cells |> filter(!Masked) |> summarise(Above_q95 = 100 * mean(Ssp_cw > quantile(Ssp_obs, 0.95)), Above_max = 100 * mean(Ssp_cw > max(Ssp_obs)), .by = c(Farm, Rep, Step)) |> summarise(across(c(Above_q95, Above_max), \(x) round(mean(x), 1)), .by = c(Farm, Step)))
