## PhD birds in silvopastoral landscapes ##
# Habitat-conversion scenarios (pasture to each silvopasture type and back) at the surveyed locations, predicted from the split habitat-conversion model (habitat split into pasture, live fence, dispersed trees and forest, each habitat by 1.5 km canopy cover, by silvopasture canopy within 300 m and by rainfall, with the cover-by-height adjustment and forest cover within 300 m, so the habitat-specific silvopasture slopes hold forest fixed as the scenarios do).
# Each scenario changes a location's habitat label, its silvopasture canopy within 300 m and, in the buffer scenarios, its canopy cover within 1.5 km, together with every interaction column built from them; all other covariates keep their observed values, and silvopasture canopy within 300 m is kept between 0 and the highest value observed at the point's habitat after conversion.
# Point-count-circle ('disc') scenarios: the 50 m disc of every location-period of one habitat is converted; pasture converted to a silvopasture type takes the 50 m disc silvopasture canopy of a randomly drawn real location of that type in place of its own, a silvopasture type converted to pasture loses its disc's silvopasture canopy (its forest stays); with the whole-buffer silvopasture measure this changes silvopasture canopy within 300 m by the disc's change times 1/36 (the disc's share of the buffer), the ring measure leaves out the disc, and canopy cover within 1.5 km is unchanged as its ring starts at 50 m.
# Buffer scenarios: all pasture within every point's 300 m buffer becomes one silvopasture type at the canopy density (silvopasture canopy per unit of pasture plus silvopasture area in the 50 m disc) of a randomly drawn real location of that type, so pasture points take that type's label and every point's silvopasture canopy rises; or all silvopasture within 300 m becomes pasture (silvopasture canopy 0, both types' points labelled pasture); canopy cover within 1.5 km changes by the converted area's share of the ring times the type's canopy gain (see Canopy cover change from conversion).
# Donor locations are drawn independently for each converted location and posterior draw, so the intervals carry both model uncertainty and the observed variation in how much canopy a point of that type has.
# Counterfactual occupancy comes from the fitted occupancy probability of each species at each surveyed location-period and draw (which already carries the location's spatial effect) by adding the change in the linear predictor on the logit scale; the latent occupancy states are not used, as they are fixed at 1 wherever a species was detected and so cannot respond to a scenario.
# Change in expected richness = sum over the modelled species of counterfactual minus fitted occupancy, per draw; summaries are the mean over the changed location-periods per draw, then the posterior median and CrI.
# Overall change in landscape richness, ignoring the sampling design: expected number of species across one average location-period of each habitat, sum over species of 1 - product over habitats of (1 - the habitat's mean occupancy), so species shared between habitats count once and each habitat weighs the same; assumes a species' presence is independent among the four habitats.
# For the locations whose habitat switches, the share of the gap to the real locations of the new habitat that conversion closes, per draw: in expected richness, (after - before) / (target - before); in composition, 1 - Bray-Curtis(after, target) / Bray-Curtis(before, target), where each community is the mean occupancy of every species over the group's location-periods (Bray-Curtis on occupancy probabilities).
# Composition is drawn as an NMDS of the real location-periods, held fixed, with each scenario's converted location-periods added to it (vegan::MDSaddpoints), so the simulated communities never shape the ordination of the real ones.

# Libraries ---------------------------------------------------------------
library(tidyverse)
ggplot2::theme_set(cowplot::theme_cowplot())
source("Scripts/spOcc_fns.R")

# Configuration -----------------------------------------------------------
## Species set: "97" (species detected on at least 19 visits) or "271" (all species, range-clipped); its inputs and fit name come from current_fits (spOcc_fns.R)
Species_set <- "271"
## Fit driving the scenarios: the split habitat-conversion model (corrected land cover of 2026-11-27, canopy-weighted silvopasture within 300 m), found by species set and fit tag
Occ_mod_path <- find_fit(Species_set, paste0("full1500_f300_cw_split_f2_inits", current_fits[[Species_set]]$fit_suffix))
# Stacked list the multi-season list was built from (one row per surveyed location-period, with the survey ID that links to the landscape metrics) and the multi-season list, for the location and period order of the fit's arrays (which carry no names)
msOcc_l_path <- paste0("Derived/Rdata/Model_input/Stacked/msOcc_l_meta_", Species_set, "_", current_fits[[Species_set]]$data_tag, ".rds")
tmsOcc_l_path <- paste0("Derived/Rdata/Model_input/Temporal/tmsOcc_l_meta_", Species_set, "_", current_fits[[Species_set]]$data_tag, ".rds")
# Land cover within 300 m of each point (percent forest, intensive pasture, silvopasture, other) per visit, also used with the point table for the silvopasture type of each silvopasture location (as in the fit)
Lsm_path <- "../Farm_diversity/Derived/Excels/Event_covs_lsm.csv"
Site_covs_path <- "../Ssp-bird-data-wrangling/Derived/Excels/Site_covs.csv"
# Canopy-weighted silvopasture within 300 m (whole disc and the ring from 50 m out) and land cover of the 50 m disc of each survey, written by the silvopasture-canopy script
Ssp_canopy_csv <- "Derived/Excels/Model_inputs/Ssp_canopy_by_survey.csv"
# Canopy cover within 1.5 km (ring from 50 m out, percent) of each surveyed row, written by the scale-of-effect script, and the radius the model uses
Fit_covs_path <- "Derived/Excels/Model_inputs/Scale_of_effect_fit_covs.csv"
Cover_radius_m <- 1500
# Canopy rasters (farm x year clips, else the national map) used for the ring covers, and the cache of mean canopy cover in each pasture or silvopasture location's 50 m disc
Clip_dir <- "../Farm_diversity/Data/Geospatial/canopy_rasters"
National_dir <- "../Geospatial_data/Environmental"
Raster_years <- c(2013, 2014, 2016, 2017, 2019, 2022, 2024)
Utm_crs <- "EPSG:32618"
Disc_canopy_csv <- "Derived/Excels/Model_inputs/Canopy_disc50_by_location.csv"

# Converting a point's own Disc_radius_m disc changes silvopasture canopy within Buffer_radius_m by the disc's change in silvopasture canopy times the disc's share of the buffer
Disc_radius_m <- 50
Buffer_radius_m <- 300
Disc_share_pct <- 100 * (Disc_radius_m / Buffer_radius_m)^2
Donor_seed <- 20261124
# Donor canopy densities come only from discs at least Min_ag_disc_pct pasture plus silvopasture, so no density rests on a sliver of farmland; raster canopy gains compare discs at least Ag_disc_pct pasture plus silvopasture
Min_ag_disc_pct <- 50
Ag_disc_pct <- 90

## Scenarios: each converts habitat From to habitat To ('Ssp' = both silvopasture types), in each location's 50 m disc or in every location's 300 m buffer
Scenarios <- tribble(
  ~Scenario,               ~From,             ~To,               ~Extent,
  "disc_pasture_to_lf",    "Pastizales",      "Live_fence",      "disc",
  "disc_pasture_to_dt",    "Pastizales",      "Dispersed_trees", "disc",
  "disc_lf_to_pasture",    "Live_fence",      "Pastizales",      "disc",
  "disc_dt_to_pasture",    "Dispersed_trees", "Pastizales",      "disc",
  "buffer_pasture_to_lf",  "Pastizales",      "Live_fence",      "buffer",
  "buffer_pasture_to_dt",  "Pastizales",      "Dispersed_trees", "buffer",
  "buffer_ssp_to_pasture", "Ssp",             "Pastizales",      "buffer"
)
ci_level <- 0.95
## Composition ordination: posterior draws averaged into the Bray-Curtis dissimilarities, NMDS dimensions and random starts (as in the NMDS script)
Ord_n_draws <- 50
Ord_k <- 3
Ord_try <- 20
Ord_seed <- 123

# Output names carry the species count, so the two species sets' tables and figures sit side by side
Out_csv <- paste0("Derived/Excels/Habitat_conversion/Habitat_conversion_summary_", Species_set, ".csv")
Out_species_csv <- paste0("Derived/Excels/Habitat_conversion/Habitat_conversion_species_", Species_set, ".csv")
Out_locations_csv <- paste0("Derived/Excels/Habitat_conversion/Habitat_conversion_locations_", Species_set, ".csv")
Out_landscape_csv <- paste0("Derived/Excels/Habitat_conversion/Habitat_conversion_landscape_", Species_set, ".csv")
Fig_dir <- file.path("Figures/Habitat_conversion", paste0(Species_set, "spp"))

level_labels <- c(Pastizales = "Pasture", Live_fence = "Live fence", Dispersed_trees = "Dispersed trees", Bosque = "Forest")
level_colors <- c(Pasture = "#eda100", `Live fence` = "#a294f0", `Dispersed trees` = "#3d2a9e", Forest = "#008300")
Scenario_labels <- c(disc_pasture_to_lf = "Pasture to\nlive fence", disc_pasture_to_dt = "Pasture to\ndispersed trees", disc_lf_to_pasture = "Live fence\nto pasture", disc_dt_to_pasture = "Dispersed trees\nto pasture",
  buffer_pasture_to_lf = "All pasture to\nlive fence", buffer_pasture_to_dt = "All pasture to\ndispersed trees", buffer_ssp_to_pasture = "All silvopasture\nto pasture")
Scenario_titles <- c(disc_pasture_to_lf = "Pasture to live fence, point count circle (50 m)", disc_pasture_to_dt = "Pasture to dispersed trees, point count circle (50 m)", disc_lf_to_pasture = "Live fence to pasture, point count circle (50 m)", disc_dt_to_pasture = "Dispersed trees to pasture, point count circle (50 m)",
  buffer_pasture_to_lf = "All pasture to live fence, within 300 m", buffer_pasture_to_dt = "All pasture to dispersed trees, within 300 m", buffer_ssp_to_pasture = "All silvopasture to pasture, within 300 m")

## Focus scenarios, drawn alone in a slimmed ordination figure and in the ranked species figure
Focus_scenarios <- c("buffer_pasture_to_lf", "buffer_pasture_to_dt")
## Ranked species figure: species named at each end of the pasture-to-dispersed-trees ranking, the posterior probability of a gain beyond which a change counts as likely, and common names for the species likely to be named (scientific name otherwise)
Rank_label_n <- c(top = 5, bottom = 3)
P_gain_cut <- 0.9
Common_names <- c(Setophaga_striata = "Blackpoll Warbler", Camptostoma_obsoletum = "Southern Beardless-Tyrannulet", Piranga_rubra = "Summer Tanager", Troglodytes_aedon = "House Wren", Pachyramphus_polychopterus = "White-winged Becard",
  Sturnella_magna = "Eastern Meadowlark", Vanellus_chilensis = "Southern Lapwing", Zenaida_auriculata = "Eared Dove")

# Functions ---------------------------------------------------------------
# Bray-Curtis dissimilarity between matching rows of two draws x species matrices of occupancy probabilities
bray_curtis_rows <- function(comm_a, comm_b) rowSums(abs(comm_a - comm_b)) / rowSums(comm_a + comm_b)

# Load data ---------------------------------------------------------------
Occ_mod <- readRDS(Occ_mod_path)
X <- Occ_mod$X
psi <- Occ_mod$psi.samples
beta <- Occ_mod$beta.samples
sp_names <- Occ_mod$sp.names
rm(Occ_mod)
invisible(gc())
n_draws <- nrow(beta)
Site_levels <- dimnames(readRDS(tmsOcc_l_path)$y)[[2]]
Time_levels <- dimnames(readRDS(tmsOcc_l_path)$y)[[3]]
stopifnot(length(Site_levels) == dim(X)[1], length(Time_levels) == dim(X)[2])
## The fit's silvopasture canopy column: whole 300 m disc (Ssp_cw), which a disc conversion changes, or the ring from 50 to 300 m (Ssp_cw_ring), which it does not
Ssp_col <- intersect(c("Ssp_cw", "Ssp_cw_ring"), dimnames(X)[[3]])
stopifnot(length(Ssp_col) == 1)
Habitat_cols <- paste0("Habitat_split", setdiff(names(level_labels), "Pastizales"))
stopifnot(all(Habitat_cols %in% dimnames(X)[[3]]))

## Surveyed location-periods of the multi-season fit, linked to their survey ID through the stacked list (site name = the fit's location index, period = year group and season), with the location code from the land-cover table; the survey year is the latest within the location-period, snapped to the nearest canopy raster year, as for the ring covers
Stacked_oc <- readRDS(msOcc_l_path)$occ.covs
Scaling <- read_csv(str_replace(msOcc_l_path, "\\.rds$", "_scaling.csv"), show_col_types = FALSE) %>%
  filter(Process == "occupancy")
Lsm_rows <- read_csv(Lsm_path, col_types = cols(Id_survey = "c", Year_grp = "c", Season = "c")) %>%
  slice_max(by = c(Id_survey, Year_grp, Season), order_by = Year, with_ties = FALSE) %>%
  select(Id_survey, Id_survey_no_dc, Year_grp, Season, Year, ssp, intpast)
Cells <- Stacked_oc %>%
  mutate(Habitat = split_ssp(Habitat, Id_survey, Lsm_path, Site_covs_path)) %>%
  select(Id_survey, Year_grp, Season, Site_code = Id_survey_no_dc, Habitat) %>%
  mutate(across(everything(), as.character), Site = match(Site_code, Site_levels), Period = match(paste(Year_grp, Season, sep = "."), Time_levels)) %>%
  left_join(Lsm_rows, by = c("Id_survey", "Year_grp", "Season"), relationship = "one-to-one") %>%
  left_join(read_csv(Ssp_canopy_csv, col_types = cols(Id_survey = "c", Year_grp = "c")) %>% select(Id_survey, Year_grp, Ssp_cw, Ssp_cw_ring, Ssp_cw_50, Ssp_area_poly_50, Pasture_50), by = c("Id_survey", "Year_grp"), relationship = "many-to-one") %>%
  left_join(read_csv(Fit_covs_path, col_types = cols(Id_survey = "c", Year_grp = "c", Season = "c")) %>% filter(Radius_m == Cover_radius_m) %>% select(Id_survey, Year_grp, Season, Cover_pct), by = c("Id_survey", "Year_grp", "Season"), relationship = "one-to-one") %>%
  ## Pasture in the fit's silvopasture area (percent of the 300 m buffer, or of the ring from 50 m out), the area a buffer conversion plants
  mutate(Ssp_fit = .data[[Ssp_col]], Pasture_fit = if (Ssp_col == "Ssp_cw") intpast else pmax((100 / Disc_share_pct * intpast - Pasture_50) / (100 / Disc_share_pct - 1), 0),
    Raster_year = map_dbl(Year, \(year) Raster_years[which.min(abs(Raster_years - year))]))
stopifnot(!anyNA(Cells$Site), !anyNA(Cells$Period), !anyNA(Cells$Id_survey_no_dc), !anyNA(Cells$intpast), !anyNA(Cells$Ssp_fit), !anyNA(Cells$Ssp_cw_50), !anyNA(Cells$Pasture_50), !anyNA(Cells$Cover_pct), !anyDuplicated(Cells[c("Site", "Period")]))
## Silvopasture canopy and canopy cover were scaled over the surveyed location-periods when the fit was built
Ssp_scaling <- tibble(Mean = mean(Cells$Ssp_fit), SD = sd(Cells$Ssp_fit))
Cover_scaling <- tibble(Mean = mean(Cells$Cover_pct), SD = sd(Cells$Cover_pct))
X_obs <- t(apply(X, 3, \(m) m[cbind(Cells$Site, Cells$Period)]))
## The canopy table and ring covers must reproduce the fitted silvopasture canopy, canopy cover and habitat, so the scenarios start from the values the model saw (ring cover is stored to 3 decimals)
stopifnot(max(abs(X_obs[Ssp_col, ] * Ssp_scaling$SD + Ssp_scaling$Mean - Cells$Ssp_fit)) < 1e-6, max(abs(X_obs["Cover_h1500", ] * Cover_scaling$SD + Cover_scaling$Mean - Cells$Cover_pct)) < 1e-3)
stopifnot(all(map_lgl(Habitat_cols, \(col) all(X_obs[col, ] == (Cells$Habitat == str_remove(col, "^Habitat_split"))))))
X_obs <- t(X_obs)

## Fitted occupancy on the logit scale, draws x species x surveyed location-periods (bounded away from 0 and 1 so the logit is finite)
cell_index <- Cells$Site + (Cells$Period - 1) * dim(X)[1]
Logit_obs <- qlogis(pmin(pmax(array(psi, c(dim(psi)[1:2], prod(dim(psi)[3:4])))[, , cell_index], 1e-12), 1 - 1e-12))
Psi_obs <- plogis(Logit_obs)
rm(psi)
invisible(gc())

# Canopy cover change from conversion ----
## Mean canopy cover in the 50 m disc of every pasture and silvopasture location in its survey years, from the same rasters as the ring covers; location-years missing from the cache are extracted and appended
Locs <- read_csv(Site_covs_path, show_col_types = FALSE) %>%
  distinct(Id_survey_no_dc, Id_scr, Long, Lat)
stopifnot(!anyDuplicated(Locs$Id_survey_no_dc), all(Cells$Id_survey_no_dc %in% Locs$Id_survey_no_dc))
Disc_canopy_old <- if (file.exists(Disc_canopy_csv)) read_csv(Disc_canopy_csv, show_col_types = FALSE) else tibble(Id_survey_no_dc = character(), Raster_year = numeric(), Canopy_disc = numeric())
Disc_missing <- Cells %>%
  filter(Habitat != "Bosque") %>%
  distinct(Id_survey_no_dc, Raster_year) %>%
  anti_join(Disc_canopy_old, by = c("Id_survey_no_dc", "Raster_year"))
if (nrow(Disc_missing) > 0) {
  Disc_missing %>%
    left_join(Locs, by = "Id_survey_no_dc", relationship = "many-to-one") %>%
    group_split(Id_scr, Raster_year) %>%
    map(\(grp) {
      pts <- terra::vect(grp, geom = c("Long", "Lat"), crs = "EPSG:4326")
      clip_path <- file.path(Clip_dir, sprintf("farm_%s_%d.tif", grp$Id_scr[1], grp$Raster_year[1]))
      canopy_r <- if (file.exists(clip_path)) terra::rast(clip_path) else terra::crop(terra::rast(file.path(National_dir, sprintf("WVCC/Colombia_WVCC_%d_50km.tif", grp$Raster_year[1]))), terra::buffer(pts, 500), snap = "out")
      mutate(select(grp, Id_survey_no_dc, Raster_year), Canopy_disc = exactextractr::exact_extract(canopy_r, sf::st_as_sf(terra::buffer(pts, width = Disc_radius_m)), "mean", progress = FALSE))
    }) %>%
    list_rbind() %>%
    mutate(Canopy_disc = round(Canopy_disc, 3)) %>%
    bind_rows(Disc_canopy_old) %>%
    arrange(Id_survey_no_dc, Raster_year) %>%
    write_csv(Disc_canopy_csv)
}
Disc_canopy <- read_csv(Disc_canopy_csv, show_col_types = FALSE)
stopifnot(!anyNA(Disc_canopy$Canopy_disc), max(Disc_canopy$Canopy_disc) <= 100)
## Canopy cover (percentage points; the rasters store percent) gained where pasture becomes each silvopasture type, or lost where silvopasture of either type becomes pasture: mean canopy cover in the 50 m discs of each habitat's location-periods whose disc is at least Ag_disc_pct pasture plus silvopasture, minus that of pasture
Disc_by_habitat <- Cells %>%
  filter(Habitat != "Bosque", Pasture_50 + Ssp_area_poly_50 >= Ag_disc_pct) %>%
  inner_join(Disc_canopy, by = c("Id_survey_no_dc", "Raster_year"), relationship = "many-to-one") %>%
  mutate(Group = if_else(Habitat == "Pastizales", "Pastizales", "Ssp")) %>%
  {bind_rows(summarise(., Canopy_disc = mean(Canopy_disc), N = n(), .by = Habitat), summarise(filter(., Group == "Ssp"), Habitat = "Ssp", Canopy_disc = mean(Canopy_disc), N = n()))}
Canopy_gain <- with(Disc_by_habitat, set_names(Canopy_disc - Canopy_disc[Habitat == "Pastizales"], Habitat))

## Area of the 1.5 km ring (50 m out) covered by the 300 m buffers of all surveyed locations, and the shares of pasture and silvopasture in it (each buffer's share averaged over its surveyed periods, buffers weighted by their overlap with the ring)
Loc_shares <- Cells %>%
  summarise(intpast = mean(intpast), ssp = mean(ssp), .by = c(Site, Id_survey_no_dc)) %>%
  left_join(Locs, by = "Id_survey_no_dc", relationship = "many-to-one") %>%
  arrange(Site) %>%
  sf::st_as_sf(coords = c("Long", "Lat"), crs = "EPSG:4326") %>%
  sf::st_transform(Utm_crs)
Buffers <- sf::st_geometry(sf::st_buffer(Loc_shares, Buffer_radius_m))
Rings <- sf::st_sfc(map2(sf::st_geometry(sf::st_buffer(Loc_shares, Cover_radius_m)), sf::st_geometry(sf::st_buffer(Loc_shares, Disc_radius_m)), sf::st_difference), crs = Utm_crs)
Ring_overlap <- imap(sf::st_intersects(Rings, Buffers), \(nb, i) {
  overlap <- map_dbl(nb, \(j) sum(as.numeric(sf::st_area(sf::st_intersection(Buffers[j], Rings[i])))))
  tibble(Site = Loc_shares$Site[i], Ring_area = as.numeric(sf::st_area(Rings[i])), Union_area = as.numeric(sf::st_area(sf::st_intersection(sf::st_union(Buffers[nb]), Rings[i]))),
    Pasture_share = weighted.mean(Loc_shares$intpast[nb], overlap) / 100, Ssp_share = weighted.mean(Loc_shares$ssp[nb], overlap) / 100)
}) %>% list_rbind()
## Change in ring canopy cover (percentage points) when every buffer's pasture becomes one silvopasture type, or every buffer's silvopasture becomes pasture
Cells <- Cells %>%
  left_join(Ring_overlap, by = "Site", relationship = "many-to-one") %>%
  mutate(dCover_Live_fence = Union_area * Pasture_share * Canopy_gain[["Live_fence"]] / Ring_area, dCover_Dispersed_trees = Union_area * Pasture_share * Canopy_gain[["Dispersed_trees"]] / Ring_area,
    dCover_Pastizales = -Union_area * Ssp_share * Canopy_gain[["Ssp"]] / Ring_area)

# Scenarios ---------------------------------------------------------------
## Highest observed silvopasture canopy within 300 m of each habitat, in the fit's measure
Ssp_max <- tapply(Cells$Ssp_fit, Cells$Habitat, max)
## Donors: each real live-fence and dispersed-tree location's 50 m disc silvopasture canopy (percent of the disc) and canopy density (that canopy per unit of the disc's pasture plus silvopasture area, from discs at least Min_ag_disc_pct farmland), means over its surveyed periods
Donor_pool <- Cells %>%
  filter(Habitat %in% c("Live_fence", "Dispersed_trees")) %>%
  mutate(Ag_50 = Pasture_50 + Ssp_area_poly_50, Density = if_else(Ag_50 >= Min_ag_disc_pct, Ssp_cw_50 / Ag_50, NA_real_)) %>%
  summarise(Ssp_cw_50 = mean(Ssp_cw_50), Density = mean(Density, na.rm = TRUE), .by = c(Habitat, Site)) %>%
  arrange(Habitat, Site)
## The donor value each location receives in each posterior draw, one donor location drawn per converted location and draw, so a location's periods share their donor
set.seed(Donor_seed)
draw_donors <- \(values, habitat) map(split(values, habitat), \(pool) matrix(sample(pool[!is.na(pool)], n_draws * length(Site_levels), replace = TRUE), n_draws))
Donor_disc <- draw_donors(Donor_pool$Ssp_cw_50, Donor_pool$Habitat)
Donor_density <- draw_donors(Donor_pool$Density, Donor_pool$Habitat)
probs <- c((1 - ci_level) / 2, 0.5, 1 - (1 - ci_level) / 2)
Prec_scaling <- filter(Scaling, Covariate == "Tot_prec")
## Expected richness and mean community (mean occupancy of each species) over the real location-periods of each habitat, per draw: the targets converted locations are compared with
Habitat_cells <- split(seq_len(nrow(Cells)), unname(level_labels[Cells$Habitat]))
Rich_by_habitat <- map(Habitat_cells, \(idx) rowMeans(apply(Psi_obs[, , idx, drop = FALSE], c(1, 3), sum)))
Comm_by_habitat <- map(Habitat_cells, \(idx) rowMeans(Psi_obs[, , idx, drop = FALSE], dims = 2))
Ord_draws <- round(seq(1, n_draws, length.out = Ord_n_draws))
Ssp_cols <- colnames(X_obs)[map_lgl(strsplit(colnames(X_obs), ":", fixed = TRUE), \(parts) Ssp_col %in% parts)]
Other_cols <- setdiff(colnames(X_obs), Ssp_cols)
Cover_range <- range(Cells$Cover_pct)
Scenario_results <- pmap(Scenarios, \(Scenario, From, To, Extent) {
  from_set <- if (From == "Ssp") c("Live_fence", "Dispersed_trees") else From
  convert <- Cells$Habitat %in% from_set
  habitat_new <- if_else(convert, To, Cells$Habitat)
  To_label <- level_labels[[To]]
  ## New silvopasture canopy within 300 m per draw and location-period, kept between 0 and the highest value observed at the new habitat: disc scenarios replace the converted disc's silvopasture canopy by the donor's (none when converting to pasture), buffer scenarios plant all pasture at the donor's canopy density or remove all silvopasture
  ssp_raw <- if (Extent == "disc") {
    disc_new <- if (To == "Pastizales") matrix(0, n_draws, nrow(Cells)) else Donor_disc[[To]][, Cells$Site, drop = FALSE]
    d_disc <- if (Ssp_col == "Ssp_cw") Disc_share_pct / 100 * sweep(disc_new, 2, Cells$Ssp_cw_50) else 0 * disc_new
    sweep(d_disc * rep(convert, each = n_draws), 2, Cells$Ssp_fit, `+`)
  } else if (To == "Pastizales") {
    matrix(0, n_draws, nrow(Cells))
  } else {
    sweep(Donor_density[[To]][, Cells$Site, drop = FALSE] * rep(Cells$Pasture_fit, each = n_draws), 2, Cells$Ssp_fit, `+`)
  }
  ssp_new <- pmin(pmax(ssp_raw, 0), rep(Ssp_max[habitat_new], each = n_draws))
  cover_new <- if (Extent == "buffer") pmin(pmax(Cells$Cover_pct + Cells[[paste0("dCover_", To)]], Cover_range[1]), Cover_range[2]) else Cells$Cover_pct
  ## Counterfactual design matrix: habitat dummies and scaled canopy cover replaced, every interaction column recomputed as the product of its parts; silvopasture varies by draw, so its column is set to 1 here and the columns containing it are multiplied by each draw's scaled silvopasture below
  X_new <- X_obs
  for (col in Habitat_cols) X_new[, col] <- as.numeric(habitat_new == str_remove(col, "^Habitat_split"))
  X_new[, "Cover_h1500"] <- (cover_new - Cover_scaling$Mean) / Cover_scaling$SD
  X_new[, Ssp_col] <- 1
  for (col in str_subset(colnames(X_new), ":")) X_new[, col] <- apply(X_new[, strsplit(col, ":", fixed = TRUE)[[1]], drop = FALSE], 1, prod)
  changed <- which(rowSums(abs(X_new[, Other_cols, drop = FALSE] - X_obs[, Other_cols, drop = FALSE])) > 1e-12 | colSums(abs(sweep(ssp_new, 2, Cells$Ssp_fit))) > 1e-12)
  dX_other <- X_new[changed, Other_cols, drop = FALSE] - X_obs[changed, Other_cols, drop = FALSE]
  ssp_scaled <- (ssp_new[, changed, drop = FALSE] - Ssp_scaling$Mean) / Ssp_scaling$SD

  ## Change in occupancy per draw, changed location-period and species; species coefficients are named "<coefficient>-<species>"
  dPsi <- vapply(seq_along(sp_names), \(s) {
    b <- beta[, paste(colnames(X_obs), sp_names[s], sep = "-"), drop = FALSE]
    colnames(b) <- colnames(X_obs)
    d_eta <- b[, Other_cols, drop = FALSE] %*% t(dX_other) + ssp_scaled * (b[, Ssp_cols, drop = FALSE] %*% t(X_new[changed, Ssp_cols, drop = FALSE])) - b[, Ssp_cols, drop = FALSE] %*% t(X_obs[changed, Ssp_cols, drop = FALSE])
    plogis(Logit_obs[, s, changed, drop = FALSE][, 1, ] + d_eta) - Psi_obs[, s, changed, drop = FALSE][, 1, ]
  }, matrix(0, n_draws, length(changed)))
  dRich <- apply(dPsi, c(1, 2), sum)
  Rich_obs <- apply(Psi_obs[, , changed, drop = FALSE], c(1, 3), sum)

  ## Mean over the changed location-periods per draw, for all of them and by their original habitat
  habitat_from <- unname(level_labels[Cells$Habitat[changed]])
  groups <- c(list(All = seq_along(changed)), split(seq_along(changed), habitat_from))
  summary_df <- imap(groups, \(idx, group) {
    d <- rowMeans(dRich[, idx, drop = FALSE])
    q <- quantile(d, probs)
    rich_before <- rowMeans(Rich_obs[, idx, drop = FALSE])
    q_after <- quantile(rich_before + d, probs)
    ## Share of the gap to the new habitat closed, only for the groups whose habitat switched
    if (group %in% level_labels[from_set]) {
      q_gap <- quantile(d / (Rich_by_habitat[[To_label]] - rich_before), probs)
      comm_before <- rowMeans(Psi_obs[, , changed[idx], drop = FALSE], dims = 2)
      comm_after <- comm_before + apply(dPsi[, idx, , drop = FALSE], c(1, 3), mean)
      bc_before <- bray_curtis_rows(comm_before, Comm_by_habitat[[To_label]])
      bc_after <- bray_curtis_rows(comm_after, Comm_by_habitat[[To_label]])
      q_comp <- quantile(1 - bc_after / bc_before, probs)
      target <- c(median(Rich_by_habitat[[To_label]]), median(bc_before), median(bc_after))
    } else {
      q_gap <- q_comp <- rep(NA_real_, 3)
      target <- rep(NA_real_, 3)
    }
    tibble(Scenario = Scenario, Habitat_from = group, N_cells = length(idx), N_locations = n_distinct(Cells$Site[changed][idx]),
      Rich_obs = median(rich_before), dRich_low = q[[1]], dRich_median = q[[2]], dRich_high = q[[3]], P_gt0 = mean(d > 0),
      dSsp_mean = mean(sweep(ssp_new[, changed[idx], drop = FALSE], 2, Cells$Ssp_fit[changed][idx])), dCover_mean = mean(cover_new[changed][idx] - Cells$Cover_pct[changed][idx]), N_ssp_capped = mean(rowSums(ssp_new[, changed[idx], drop = FALSE] != ssp_raw[, changed[idx], drop = FALSE])),
      Rich_after_low = q_after[[1]], Rich_after_median = q_after[[2]], Rich_after_high = q_after[[3]], Rich_target = target[1],
      Gap_closed_low = q_gap[[1]], Gap_closed_median = q_gap[[2]], Gap_closed_high = q_gap[[3]],
      BC_before = target[2], BC_after = target[3], Comp_closed_low = q_comp[[1]], Comp_closed_median = q_comp[[2]], Comp_closed_high = q_comp[[3]])
  }) %>% list_rbind()
  ## Species: mean change in occupancy over the changed location-periods of each original habitat, per draw
  species_df <- imap(groups[-1], \(idx, group) {
    sp_draws <- apply(dPsi[, idx, , drop = FALSE], c(1, 3), mean)
    tibble(Scenario = Scenario, Habitat_from = group, Species = sp_names, dPsi_low = apply(sp_draws, 2, quantile, probs[1]), dPsi_median = apply(sp_draws, 2, median), dPsi_high = apply(sp_draws, 2, quantile, probs[3]), P_gt0 = colMeans(sp_draws > 0))
  }) %>% list_rbind()
  ## Locations: change averaged over each changed location's surveyed periods per draw, with the location's observed covariates (original units, averaged over its periods)
  site_draws <- t(rowsum(t(dRich), Cells$Site[changed])) / rep(as.vector(table(Cells$Site[changed])), each = n_draws)
  location_df <- tibble(Site = as.integer(colnames(site_draws)), dRich_low = apply(site_draws, 2, quantile, probs[1]), dRich_median = apply(site_draws, 2, median), dRich_high = apply(site_draws, 2, quantile, probs[3])) %>%
    left_join(Cells[changed, ] %>%
      mutate(Tot_prec = X_obs[changed, "Tot_prec"] * Prec_scaling$SD + Prec_scaling$Mean) %>%
      summarise(Habitat_from = unname(level_labels[Habitat[1]]), Cover_pct = mean(Cover_pct), !!Ssp_col := mean(Ssp_fit), Tot_prec = mean(Tot_prec), .by = Site), by = "Site") %>%
    mutate(Scenario = Scenario, .before = 1)
  ## Landscape richness ignoring the sampling design: expected number of species across one average location-period of each original habitat (the union of the four habitats' mean communities, so a species shared between habitats counts once, and each habitat weighs the same whatever its number of surveyed location-periods), before and after, per draw
  comm_after <- imap(Comm_by_habitat, \(comm, habitat) {
    idx <- which(habitat_from == habitat)
    if (!length(idx)) return(comm)
    comm + apply(dPsi[, idx, , drop = FALSE], c(1, 3), sum) / length(Habitat_cells[[habitat]])
  })
  union_richness <- \(comms) rowSums(1 - reduce(map(comms, \(comm) 1 - comm), `*`))
  rich_landscape <- union_richness(Comm_by_habitat)
  d_landscape <- union_richness(comm_after) - rich_landscape
  q_landscape <- quantile(d_landscape, probs)
  landscape_df <- tibble(Scenario = Scenario, Rich_landscape_before = median(rich_landscape), dRich_landscape_low = q_landscape[[1]], dRich_landscape_median = q_landscape[[2]], dRich_landscape_high = q_landscape[[3]], P_gt0 = mean(d_landscape > 0))
  ## Counterfactual occupancy of the changed location-periods at the ordination draws, draws x species x changed location-periods
  psi_new <- Psi_obs[Ord_draws, , changed, drop = FALSE] + aperm(dPsi[Ord_draws, , , drop = FALSE], c(1, 3, 2))
  list(summary = summary_df, species = species_df, locations = location_df, landscape = landscape_df, changed = changed, psi_new = psi_new)
})
names(Scenario_results) <- Scenarios$Scenario

# Outputs -----------------------------------------------------------------
Summary <- map(Scenario_results, "summary") %>%
  list_rbind() %>%
  mutate(across(c(Rich_obs, starts_with("dRich"), dSsp_mean, dCover_mean, starts_with("Rich_after"), Rich_target, starts_with("Gap_closed"), starts_with("BC_"), starts_with("Comp_closed")), \(x) round(x, 3)), P_gt0 = round(P_gt0, 3))
write_csv(Summary, Out_csv)
Species <- map(Scenario_results, "species") %>%
  list_rbind() %>%
  mutate(across(starts_with("dPsi"), \(x) round(x, 4)), P_gt0 = round(P_gt0, 3)) %>%
  arrange(Scenario, Habitat_from, Species)
write_csv(Species, Out_species_csv)
Locations <- map(Scenario_results, "locations") %>%
  list_rbind() %>%
  mutate(across(c(starts_with("dRich"), Cover_pct, all_of(Ssp_col)), \(x) round(x, 3)), Tot_prec = round(Tot_prec, 1)) %>%
  arrange(Scenario, Site)
write_csv(Locations, Out_locations_csv)
Landscape <- map(Scenario_results, "landscape") %>%
  list_rbind() %>%
  mutate(across(c(Rich_landscape_before, starts_with("dRich")), \(x) round(x, 3)), P_gt0 = round(P_gt0, 3))
write_csv(Landscape, Out_landscape_csv)
dir.create(Fig_dir, showWarnings = FALSE, recursive = TRUE)

## Change in expected richness by scenario and original habitat: posterior median and CrI of the mean over changed location-periods, with each changed location's posterior median behind it; two panels, one per conversion extent (a: point count circle, b: within 300 m), on a shared y-axis with each habitat's median change written in one row above the data, and in panel b the overall change in landscape richness ignoring the sampling design (union of the four habitats' mean communities) in a row below the data
Disc_scenarios <- filter(Scenarios, Extent == "disc")$Scenario
Buffer_scenarios <- filter(Scenarios, Extent == "buffer")$Scenario
Plot_df <- filter(Summary, Habitat_from != "All") %>% mutate(Scenario_key = Scenario, Scenario = factor(Scenario_labels[Scenario], levels = Scenario_labels), Habitat_from = factor(Habitat_from, levels = names(level_colors)))
Loc_df <- mutate(Locations, Scenario_key = Scenario, Scenario = factor(Scenario_labels[Scenario], levels = Scenario_labels), Habitat_from = factor(Habitat_from, levels = names(level_colors)))
Rich_label_y <- max(Loc_df$dRich_median, Plot_df$dRich_high) + 2
Overall_label_y <- min(Loc_df$dRich_median, Plot_df$dRich_low) - 2.5
Rich_limits <- range(Loc_df$dRich_median, Plot_df$dRich_low, Rich_label_y, Overall_label_y - 1)
signed <- \(x) str_replace(sprintf("%+.1f", x), "-", "−")
conversion_panel <- function(scenarios, title, y_title = "Change in expected species richness", overall = FALSE, y_limits = Rich_limits, label_size = 3.6) {
  ggplot(filter(Plot_df, Scenario_key %in% scenarios), aes(x = Scenario, y = dRich_median, color = Habitat_from)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_point(data = filter(Loc_df, Scenario_key %in% scenarios), position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8, seed = 20261107), alpha = 0.3, size = 1) +
    geom_pointrange(aes(ymin = dRich_low, ymax = dRich_high), position = position_dodge(width = 0.8), linewidth = 1, size = 0.5) +
    geom_text(aes(y = Rich_label_y, label = signed(dRich_median)), position = position_dodge(width = 0.8), size = label_size, fontface = "bold", show.legend = FALSE) +
    {if (overall) geom_text(data = filter(Landscape, Scenario %in% scenarios) %>% mutate(Scenario = factor(Scenario_labels[Scenario], levels = Scenario_labels)), aes(x = Scenario, y = Overall_label_y, label = paste0("Overall: ", signed(dRich_landscape_median), "\n(", signed(dRich_landscape_low), ", ", signed(dRich_landscape_high), ")")), inherit.aes = FALSE, size = 3.4, color = "grey20")} +
    scale_color_manual(values = level_colors, limits = names(level_colors), name = "Habitat before") +
    scale_x_discrete(drop = TRUE) +
    scale_y_continuous(limits = y_limits) +
    labs(x = NULL, y = y_title, title = title) +
    theme_bw(base_size = 13) +
    theme(plot.title = element_text(size = 13, face = "bold"))
}
# Tag style set on each panel rather than with patchwork's `&`, which fails with ggplot2 4.0 under patchwork 1.3.0
tag_theme <- theme(plot.tag = element_text(size = 16, face = "bold"))
Conversion_plot <- patchwork::wrap_plots(conversion_panel(Disc_scenarios, "Point count circle (50 m)") + theme(legend.position = "none") + tag_theme, conversion_panel(Buffer_scenarios, "Within 300 m", y_title = NULL, overall = TRUE, label_size = 2.7) + tag_theme, widths = c(1, 1)) +
  patchwork::plot_annotation(tag_levels = "a")
ggsave(file.path(Fig_dir, "Habitat_conversion_richness_overall.png"), Conversion_plot, width = 14, height = 6, bg = "white")
print(Conversion_plot)

## Expected richness before (open) and after (filled, CrI) conversion by scenario and original habitat, against the mean expected richness of the real locations of each habitat (dashed), labelled with the share of the gap to the new habitat closed for the locations whose habitat switched
Habitat_rich_df <- tibble(Habitat = names(Rich_by_habitat), Rich = map_dbl(Rich_by_habitat, median))
Before_after_plot <- ggplot(mutate(Plot_df, Scenario = factor(Scenario_titles[Scenario_key], levels = Scenario_titles)), aes(x = Habitat_from, color = Habitat_from)) +
  geom_hline(data = Habitat_rich_df, aes(yintercept = Rich, color = Habitat), linetype = "dashed") +
  geom_segment(aes(xend = Habitat_from, y = Rich_obs, yend = Rich_after_median), arrow = arrow(length = unit(0.15, "cm")), linewidth = 0.5, show.legend = FALSE) +
  geom_point(aes(y = Rich_obs), shape = 1, size = 2.5) +
  geom_pointrange(aes(y = Rich_after_median, ymin = Rich_after_low, ymax = Rich_after_high), linewidth = 1, size = 0.5) +
  geom_text(data = \(df) filter(df, !is.na(Gap_closed_median)), aes(y = pmax(Rich_after_high, Rich_obs), label = sprintf("%.0f%%", 100 * Gap_closed_median)), vjust = -0.6, size = 3.5, show.legend = FALSE) +
  facet_wrap(vars(Scenario), nrow = 2, labeller = label_wrap_gen(30)) +
  scale_color_manual(values = level_colors, limits = names(level_colors), name = "Habitat") +
  labs(x = "Habitat before", y = "Expected species richness") +
  theme_bw() +
  theme(legend.position = "bottom", axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(Fig_dir, "Habitat_conversion_richness_before_after.png"), Before_after_plot, width = 13, height = 8, bg = "white")
print(Before_after_plot)

## Species: change in occupancy at the converted points of the point-count-circle scenarios, pasture-to-type scenarios beside type-to-pasture ones, ordered by the pasture-to-dispersed-trees change
Sp_df <- filter(Species, Scenario %in% Disc_scenarios) %>%
  mutate(Type = if_else(Scenario %in% c("disc_pasture_to_lf", "disc_lf_to_pasture"), "Live fence", "Dispersed trees"), Direction = factor(if_else(str_detect(Scenario, "^disc_pasture"), "Pasture to silvopasture type", "Silvopasture type to pasture"), levels = c("Pasture to silvopasture type", "Silvopasture type to pasture")), Species = str_replace(Species, "_", " "))
## Drawn for the 97-species set only: at 271 species one row per species is unreadable (the species table still holds every species)
if (Species_set == "97") {
  Sp_order <- filter(Sp_df, Scenario == "disc_pasture_to_dt") %>% arrange(dPsi_median) %>% pull(Species)
  Species_plot <- ggplot(mutate(Sp_df, Species = factor(Species, levels = Sp_order)), aes(x = dPsi_median, y = Species, color = Type)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_pointrange(aes(xmin = dPsi_low, xmax = dPsi_high), size = 0.15, linewidth = 0.4, position = position_dodge(width = 0.6)) +
    facet_wrap(vars(Direction)) +
    scale_color_manual(values = level_colors, name = "Silvopasture type") +
    labs(x = "Change in occupancy probability", y = NULL) +
    theme_bw() +
    theme(axis.text.y = element_text(face = "italic", size = 6), legend.position = "bottom")
  ggsave(file.path(Fig_dir, "Habitat_conversion_species.png"), Species_plot, width = 8, height = 12, bg = "white")
  print(Species_plot)
}

## Species ranked by their change in occupancy at the pasture location-periods of the focus scenarios (posterior median, one point per species), colored by the posterior probability of a gain, with the largest gains and losses of the pasture-to-dispersed-trees scenario named
Evidence_levels <- c(sprintf("P(gain) > %.1f", P_gain_cut), "In between", sprintf("P(gain) < %.1f", 1 - P_gain_cut))
Rank_df <- filter(Species, Scenario %in% Focus_scenarios, Habitat_from == "Pasture") %>%
  mutate(Rank = rank(-dPsi_median, ties.method = "first"), Top = Rank <= Rank_label_n[["top"]], Bottom = Rank > n() - Rank_label_n[["bottom"]], .by = Scenario) %>%
  mutate(Evidence = factor(case_when(P_gt0 > P_gain_cut ~ Evidence_levels[1], P_gt0 < 1 - P_gain_cut ~ Evidence_levels[3], .default = Evidence_levels[2]), levels = Evidence_levels),
         Label = coalesce(unname(Common_names[Species]), str_replace(Species, "_", " ")),
         Named = Scenario == "buffer_pasture_to_dt",
         Scenario = factor(Scenario_titles[Scenario], levels = Scenario_titles[Focus_scenarios]))
Rank_plot <- ggplot(Rank_df, aes(Rank, dPsi_median, color = Evidence)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_point(size = 1.3) +
  ggrepel::geom_text_repel(data = filter(Rank_df, Named, Top), aes(label = Label), color = "black", size = 3.5, hjust = 0, nudge_x = 40, direction = "y", min.segment.length = 0, segment.color = "grey60") +
  ggrepel::geom_text_repel(data = filter(Rank_df, Named, Bottom), aes(label = Label), color = "black", size = 3.5, hjust = 1, nudge_x = -40, direction = "y", min.segment.length = 0, segment.color = "grey60") +
  facet_wrap(vars(Scenario)) +
  scale_color_manual(values = set_names(c("#2c7bb6", "grey70", "#d7191c"), Evidence_levels), name = NULL) +
  labs(x = "Species, ranked by change", y = "Change in occupancy probability") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")
ggsave(file.path(Fig_dir, "Habitat_conversion_species_ranked.png"), Rank_plot, width = 12, height = 5, bg = "white")
print(Rank_plot)

## Context dependence: change at each converted location in the point-count-circle scenarios against its canopy cover within 1.5 km, silvopasture canopy within 300 m and rainfall, with a straight line through the location medians of each scenario
Ssp_label <- c(Ssp_cw = "Silvopasture canopy within 300 m (%)", Ssp_cw_ring = "Silvopasture canopy 50-300 m (%)")[[Ssp_col]]
Context_df <- filter(Locations, Scenario %in% Disc_scenarios) %>%
  mutate(Scenario = factor(Scenario_labels[Scenario], levels = Scenario_labels[Disc_scenarios])) %>%
  pivot_longer(c(Cover_pct, all_of(Ssp_col), Tot_prec), names_to = "Covariate", values_to = "Value") %>%
  mutate(Covariate = factor(c(Cover_pct = "Canopy cover within 1.5 km (%)", set_names(Ssp_label, Ssp_col), Tot_prec = "Annual precipitation (mm)")[Covariate], levels = c("Canopy cover within 1.5 km (%)", Ssp_label, "Annual precipitation (mm)")))
Context_plot <- ggplot(Context_df, aes(x = Value, y = dRich_median, color = Scenario)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_pointrange(aes(ymin = dRich_low, ymax = dRich_high), size = 0.2, linewidth = 0.3, alpha = 0.6) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.9) +
  facet_wrap(vars(Covariate), scales = "free_x", strip.position = "bottom") +
  scale_color_manual(values = set_names(c("#a294f0", "#3d2a9e", "#e08a8a", "#a31f1f"), Scenario_labels[Disc_scenarios]), name = "Point count circle\n(50 m) converted") +
  labs(x = NULL, y = "Change in expected species richness") +
  theme_bw() +
  theme(strip.placement = "outside", strip.background = element_blank(), legend.position = "bottom")
ggsave(file.path(Fig_dir, "Habitat_conversion_context.png"), Context_plot, width = 10, height = 4.8, bg = "white")
print(Context_plot)

# Composition ordination ----
## NMDS of the real location-periods on the posterior-mean Bray-Curtis dissimilarity of their fitted occupancy (each ordination draw's matrix averaged element-wise); converted location-periods are added from their mean dissimilarity to every real location-period, so the ordination of the real ones is fixed
Bray_formula <- "(A+B-2*J)/(A+B)"
Dist_real <- map(Ord_draws, \(d) as.matrix(vegan::designdist(t(Psi_obs[d, , ]), Bray_formula, terms = "minimum"))) %>%
  reduce(`+`) / Ord_n_draws
set.seed(Ord_seed)
Nmds_real <- vegan::metaMDS(as.dist(Dist_real), k = Ord_k, try = Ord_try, trymax = Ord_try, trace = 0)
Real_scores <- tibble(Cell = seq_len(nrow(Cells)), Habitat = unname(level_labels[Cells$Habitat]), NMDS1 = Nmds_real$points[, 1], NMDS2 = Nmds_real$points[, 2])
Added_scores <- imap(Scenario_results, \(res, scenario) {
  dis <- map(seq_len(Ord_n_draws), \(k) vegan::designdist2(t(Psi_obs[Ord_draws[k], , ]), t(res$psi_new[k, , ]), Bray_formula, terms = "minimum")) %>%
    reduce(`+`) / Ord_n_draws
  added <- vegan::MDSaddpoints(Nmds_real, unclass(dis))
  tibble(Scenario = scenario, Cell = res$changed, NMDS1_new = added$points[, 1], NMDS2_new = added$points[, 2])
}) %>%
  list_rbind() %>%
  left_join(Real_scores, by = "Cell", relationship = "many-to-one") %>%
  rename(Habitat_from = Habitat) %>%
  mutate(Scenario = factor(Scenario_titles[Scenario], levels = Scenario_titles))
## 1-SD dispersion ellipse of each habitat's real location-periods on the first two axes (as vegan::ordiellipse(kind = "sd"))
Ellipses <- Real_scores %>%
  group_by(Habitat) %>%
  group_modify(\(df, key) {
    xy <- cbind(df$NMDS1, df$NMDS2)
    circle <- cbind(cos(seq(0, 2 * pi, length.out = 100)), sin(seq(0, 2 * pi, length.out = 100)))
    pts <- sweep(circle %*% chol(cov(xy)), 2, colMeans(xy), "+")
    tibble(NMDS1 = pts[, 1], NMDS2 = pts[, 2])
  }) %>%
  ungroup()
Added_centroids <- summarise(Added_scores, across(c(NMDS1, NMDS2, NMDS1_new, NMDS2_new), mean), .by = c(Scenario, Habitat_from))

## Real location-periods with their habitat's 1-SD ellipse, each changed location-period's move (thin arrows) and the move of each original habitat's mean position (bold arrows), by scenario; all scenarios, then the focus scenarios alone
nmds_plot <- \(scenarios, nrow) {
  ggplot(mapping = aes(x = NMDS1, y = NMDS2)) +
    geom_point(data = Real_scores, aes(color = Habitat), size = 0.5, alpha = 0.25) +
    geom_path(data = Ellipses, aes(color = Habitat), linewidth = 0.6) +
    geom_segment(data = filter(Added_scores, Scenario %in% Scenario_titles[scenarios]), aes(xend = NMDS1_new, yend = NMDS2_new, color = Habitat_from), linewidth = 0.2, alpha = 0.35, arrow = arrow(length = unit(0.06, "cm"))) +
    geom_segment(data = filter(Added_centroids, Scenario %in% Scenario_titles[scenarios]), aes(xend = NMDS1_new, yend = NMDS2_new, color = Habitat_from), linewidth = 1.1, arrow = arrow(length = unit(0.2, "cm"), type = "closed")) +
    facet_wrap(vars(Scenario), nrow = nrow, labeller = label_wrap_gen(30)) +
    scale_color_manual(values = level_colors, limits = names(level_colors), name = "Habitat") +
    coord_equal() +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom")
}
Nmds_plot <- nmds_plot(Scenarios$Scenario, nrow = 2)
ggsave(file.path(Fig_dir, "Habitat_conversion_nmds.png"), Nmds_plot, width = 14, height = 8, bg = "white")
print(Nmds_plot)
Nmds_focus_plot <- nmds_plot(Focus_scenarios, nrow = 1)
ggsave(file.path(Fig_dir, "Habitat_conversion_nmds_focus.png"), Nmds_focus_plot, width = 12, height = 6, bg = "white")
print(Nmds_focus_plot)

## What the first two axes track: Spearman correlation of the real location-periods' scores with their covariates (scaled model columns) and expected richness, over all location-periods and within each habitat; and the species weighted-average scores
Psi_mean <- t(colMeans(Psi_obs))
Axis_covs <- tibble(Habitat = Real_scores$Habitat, NMDS1 = Real_scores$NMDS1, NMDS2 = Real_scores$NMDS2, Richness = rowSums(Psi_mean), as_tibble(X_obs[, c(Ssp_col, "Forest_300", "Cover_h1500", "Height_h1500", "Tot_prec", "Dist_open", "Dist_inside", "Year_cont")]))
Axis_cor <- map(c(list(All = Axis_covs), split(Axis_covs, Axis_covs$Habitat)), \(df) {
  covs <- select(df, -Habitat, -NMDS1, -NMDS2) %>% select(where(\(x) sd(x) > 0))
  tibble(Covariate = names(covs), NMDS1 = round(cor(df$NMDS1, covs, method = "spearman")[1, ], 2), NMDS2 = round(cor(df$NMDS2, covs, method = "spearman")[1, ], 2))
}) %>% list_rbind(names_to = "Location_periods")
Species_scores <- vegan::wascores(Nmds_real$points[, 1:2], Psi_mean) %>%
  as_tibble(rownames = "Species") %>%
  mutate(Species = sp_names, Mean_psi = colMeans(Psi_mean)) %>%
  arrange(MDS2)

## Do the habitats' communities converge? Bray-Curtis between the mean communities of each pair of original habitats (all their location-periods, converted ones at their counterfactual occupancy), before and after each scenario, at the ordination draws
Habitat_pairs <- combn(names(Habitat_cells), 2, simplify = FALSE)
Convergence <- imap(Scenario_results, \(res, scenario) {
  psi_after <- Psi_obs[Ord_draws, , , drop = FALSE]
  psi_after[, , res$changed] <- res$psi_new
  map(Habitat_pairs, \(pair) {
    before <- bray_curtis_rows(rowMeans(Psi_obs[Ord_draws, , Habitat_cells[[pair[1]]], drop = FALSE], dims = 2), rowMeans(Psi_obs[Ord_draws, , Habitat_cells[[pair[2]]], drop = FALSE], dims = 2))
    after <- bray_curtis_rows(rowMeans(psi_after[, , Habitat_cells[[pair[1]]], drop = FALSE], dims = 2), rowMeans(psi_after[, , Habitat_cells[[pair[2]]], drop = FALSE], dims = 2))
    q <- quantile(after - before, probs)
    tibble(Scenario = scenario, Pair = paste(pair, collapse = " - "), BC_before = round(median(before), 3), BC_after = round(median(after), 3), dBC_low = round(q[[1]], 3), dBC_median = round(q[[2]], 3), dBC_high = round(q[[3]], 3), P_closer = round(mean(after < before), 3))
  }) %>% list_rbind()
}) %>% list_rbind()

## Console report
cat("Fit:", basename(Occ_mod_path), "| silvopasture column", Ssp_col, "\n")
cat("Composition NMDS of the real location-periods: stress", round(Nmds_real$stress, 3), "in", Ord_k, "dimensions\n")
cat("Spearman correlation of the NMDS axes with covariates:\n"); print(pivot_wider(Axis_cor, names_from = Location_periods, values_from = c(NMDS1, NMDS2)), width = Inf)
cat("Species at the low and high ends of NMDS axis 2:\n"); print(bind_rows(head(Species_scores, 8), tail(Species_scores, 8)), n = 16)
cat("Bray-Curtis between the mean communities of the habitats, before and after each scenario:\n"); print(Convergence, n = Inf, width = Inf)
cat("Disc share of the buffer:", round(Disc_share_pct, 2), "percentage points\n")
cat("Donor disc silvopasture canopy (%) and canopy density (canopy per unit farmland), quantiles 0 / 0.25 / 0.5 / 0.75 / 1:\n")
print(Donor_pool %>% pivot_longer(c(Ssp_cw_50, Density)) %>% filter(!is.na(value)) %>% summarise(N = n(), Q = list(round(quantile(value, c(0, 0.25, 0.5, 0.75, 1)), 2)), .by = c(Habitat, name)) %>% unnest_wider(Q))
cat("Canopy cover in the 50 m disc (%), discs at least", Ag_disc_pct, "% farmland:\n"); print(mutate(Disc_by_habitat, Canopy_disc = round(Canopy_disc, 2), Gain = round(Canopy_gain[Habitat], 2)))
cat("Ring canopy cover change (percentage points), min / median / max: all pasture to live fence", round(quantile(Cells$dCover_Live_fence, c(0, 0.5, 1)), 2), "| to dispersed trees", round(quantile(Cells$dCover_Dispersed_trees, c(0, 0.5, 1)), 2), "| all silvopasture to pasture", round(quantile(Cells$dCover_Pastizales, c(0, 0.5, 1)), 2), "\n")
print(Ssp_max)
print(select(Summary, Scenario, Habitat_from, N_cells, dRich_low, dRich_median, dRich_high, dSsp_mean, dCover_mean, N_ssp_capped, Gap_closed_median, Comp_closed_median), n = Inf, width = Inf)
