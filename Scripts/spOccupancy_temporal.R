## PhD birds in silvopastoral landscapes ##
# Multi-season (temporal) spatial multi-species occupancy model (spOccupancy::svcTMsPGOcc with svc.cols = 1, i.e. a spatially varying intercept only), adapted from Doser's space-time vignette (Extra_scripts/spaceTimeModelsHTML.Rmd): each physical location is one site with one spatial effect, and the year-group x season survey periods are a separate time dimension, so stacked copies of a location no longer need jittered coordinates
# Model family: Bernoulli occupancy and Bernoulli detection with logit links (Polya-Gamma sampler); spatial NNGP exponential process with 2 latent factors, their loadings started at an earlier fit's posterior means; no AR(1) temporal effect (periods are unequally spaced 2013-2026), time enters as a fixed effect
# Distance to the forest edge is hinge-coded: Dist_open (distance outside forest, 0 in forest) and Dist_inside (depth inside forest, 0 outside), so each side of the edge has its own slope and the habitat contrasts sit at the edge
# svcTMsPGOcc with svc.cols = 1 is the same model as stMsPGOcc (seeded runs give bit-identical draws, 2026-11-02) but, unlike stMsPGOcc, accepts range.ind (species x location, so clipping is spatial, not seasonal)
# Last section: forest-point occupancy models for groups of conservation concern, fitted to forest points only on the all-species data (see its configuration block)
# Run headless with: nohup caffeinate -is Rscript -e 'source("Scripts/spOccupancy_temporal.R")' <model(s)> > <log> 2>&1 &  (models: add, add_split, add_split_rip, add_split_hab_ssp, add_split_hab_ssp_rip_prd, add_split_year, add_split_year_farm, add_split_year_farm_wthin, add_split_year_farm_wthin_prd, add_year_wthin_rip_prd, add_split_rip_prd, the non-spatial add_year_wthin_rip_prd_farm, add_year_wthin_ripyr_prd_farm, add_year_wthin_rip_prd_farm_tpi and add_year_wthin_rip_prd_farm_tpi_elev, and the habitat-conversion models full1500_f300_rip, full1500_f300_cw, full1500_f300_cw_split and full1500_f300_cw_lc50; smoke for a 10-batch, 1-chain dimension check of every model, smoke_<model> for one; the forest-point groups Forest_all and Understory_insect, with soe<radius> for their scale-of-effect variants, short for the short chains and smoke_<group> for a dimension check); or set Rstudio_sections and source the script in RStudio; source() parses the whole file first, so editing the script during a fit cannot change it

# Load libraries ----
library(tidyverse)
library(spOccupancy)
# Pin functions that other attached packages mask (a plain assignment rather than conflicted, which turns every ambiguous call into an error)
select <- dplyr::select
filter <- dplyr::filter
source("Scripts/spOcc_fns.R")

# Functions ----
## Subset a temporal data list to some species, in the given order (anchors first)
subset_species <- function(data, species) {
  stopifnot(all(species %in% dimnames(data$y)[[1]]))
  data$y <- data$y[species, , , , drop = FALSE]
  if (!is.null(data$range.ind)) data$range.ind <- data$range.ind[species, , drop = FALSE]
  data
}

## Subset a temporal data list to some locations: detections, site and site x period occupancy covariates (factor levels absent from the subset dropped, so they get no coefficient), detection covariates, coordinates and range indicator
subset_sites <- function(data, sites) {
  keep_rows <- \(x) if (is.null(dim(x))) x[sites] else if (length(dim(x)) == 2) x[sites, , drop = FALSE] else x[sites, , , drop = FALSE]
  data$y <- data$y[, sites, , , drop = FALSE]
  data$occ.covs <- map(data$occ.covs, \(x) if (is.factor(x)) droplevels(keep_rows(x)) else keep_rows(x))
  data$det.covs <- map(data$det.covs, keep_rows)
  data$coords <- data$coords[sites, , drop = FALSE]
  if (!is.null(data$range.ind)) data$range.ind <- data$range.ind[, sites, drop = FALSE]
  data
}

## Re-standardize covariates (site vectors, site x period matrices or site x period x replicate arrays) to mean 0 and SD 1 over the surveyed cells, given as a logical array of the covariates' largest dimensions; unsurveyed cells are transformed alike
rescale_covs <- function(covs, vars, surveyed) {
  covs[vars] <- map(covs[vars], \(x) {
    values <- if (length(x) == length(surveyed)) x[surveyed] else rep(as.vector(x), length.out = length(surveyed))[surveyed]
    (x - mean(values, na.rm = TRUE)) / sd(values, na.rm = TRUE)
  })
  covs
}

## Original-unit ring canopy cover (%) and woody canopy height (m) at one radius for each stacked row (location x year-group x season), with the survey year (latest within the row) snapped to the nearest canopy-raster year, as in the scale-of-effect script
ring_canopy_rows <- function(row_keys, event_covs, height_rings, raster_years, radius_m) {
  event_years <- event_covs %>%
    mutate(Id_survey = as.character(Id_survey)) %>%
    distinct(Id_survey, Id_survey_no_dc, Year_grp, Season, Year) %>%
    slice_max(by = c(Id_survey, Year_grp, Season), order_by = Year, with_ties = FALSE)
  row_keys %>%
    left_join(event_years, by = c("Id_survey", "Year_grp", "Season"), relationship = "one-to-one") %>%
    mutate(Raster_year = map_dbl(Year, \(year) raster_years[which.min(abs(raster_years - year))])) %>%
    left_join(filter(height_rings, Radius_m == radius_m), by = c("Id_survey_no_dc", "Raster_year"), relationship = "many-to-one") %>%
    mutate(Cover_pct = 100 * Canopy_cover_check, Height_m = Canopy_height_woody_ring)
}

## Loadings starting values: an earlier fit's loadings re-expressed relative to the group's anchors (one per factor) (multiplying by the inverse of the anchors' block leaves the implied spatial covariance unchanged and gives the anchors the identity rows spOccupancy requires); species without earlier loadings start at 0
reanchor_loadings <- function(loadings, species, anchors) {
  known <- intersect(species, rownames(loadings))
  n_factors <- length(anchors)
  lambda <- matrix(0, length(species), n_factors, dimnames = list(species, NULL))
  lambda[known, ] <- loadings[known, seq_len(n_factors), drop = FALSE] %*% solve(loadings[anchors, seq_len(n_factors), drop = FALSE])
  lambda[upper.tri(lambda)] <- 0
  diag(lambda) <- 1
  lambda
}

## Location ID (as in the wrangling repo's Site_covs / Event_covs) of each integer-coded site, through the survey IDs; a named vector, names = the data list's site codes
site_location_ids <- function(occ_covs, event_covs) {
  key <- unique(data.frame(Site = as.character(occ_covs$Id_survey_no_dc), Id_survey = occ_covs$Id_survey))
  key$Location <- event_covs$Id_survey_no_dc[match(key$Id_survey, event_covs$Id_survey)]
  key <- unique(key[c("Site", "Location")])
  stopifnot(!anyDuplicated(key$Site), !anyNA(key$Location))
  setNames(key$Location, key$Site)
}

## Replace the detection covariate Prob_breed with a breeding curve (rows of the guild breeding table for one guild): each surveyed cell's day of year is recovered from the standardized Julian_day array, the curve's logit value looked up by location and day, and the result standardized over surveyed cells
swap_breeding <- function(data, curves, julian_mean, julian_sd, site_ids) {
  jd_raw <- data$det.covs$Julian_day * julian_sd + julian_mean
  stopifnot(all(abs(jd_raw - round(jd_raw)) < 1e-6, na.rm = TRUE))
  sites <- array(site_ids[dimnames(jd_raw)[[1]]], dim(jd_raw))
  value <- curves$Logit_breed[match(paste(sites, round(jd_raw)), paste(curves$Id_survey_no_dc, curves$Julian_day))]
  stopifnot(identical(is.na(value), is.na(as.vector(jd_raw))))
  data$det.covs$Prob_breed <- array((value - mean(value, na.rm = TRUE)) / sd(value, na.rm = TRUE), dim(jd_raw), dimnames(jd_raw))
  data
}

## Forest-point formulas to fit, named by their fit-name suffix: one scale-of-effect variant per radius in soe_radii_m (the 1.5 km canopy cover and woody canopy height replaced by the same pair in the ring from 50 m out to that radius, or dropped for radius 0), or the model itself when soe_radii_m is empty
forest_variant_formulas <- function(formula, soe_radii_m, landscape_canopy = "Cover_h1500 * Height_h1500") {
  text <- deparse1(formula)
  stopifnot(str_detect(text, fixed(landscape_canopy)))
  variants <- map(soe_radii_m, \(radius) as.formula(if (radius == 0) str_remove(text, fixed(paste(" +", landscape_canopy))) else str_replace(text, fixed(landscape_canopy), paste0("Cover_r", radius, " * Height_r", radius)))) %>% set_names(paste0("_soe", soe_radii_m))
  if (length(variants)) variants else set_names(list(formula), "")
}

## Split a site x period time covariate into a between-group part (each group's mean over its surveyed site-periods, repeated across its cells) and a within-group part (each cell's deviation from that mean); group = one value per site (e.g. farm), surveyed = logical site x period matrix
split_time_wthin_btwn <- function(x, group, surveyed) {
  group_mean <- tapply(x[surveyed], matrix(group, nrow(x), ncol(x))[surveyed], mean)
  between <- matrix(group_mean[as.character(group)], nrow(x), ncol(x), dimnames = dimnames(x))
  list(between = between, within = x - between)
}

# Configuration ----
## Species set: "97" (species detected on at least 19 visits) or "271" (all species, range-clipped), both on the land cover as corrected on 2026-11-27 with the Unillanos distance fix (earlier fits: 275 species on the corrected land cover, 98 and 278 species on the earlier land cover with 459 location-periods); both share the 457 surveyed location-periods and every covariate, and fit names carry the species count
Species_set <- "271"
## Stacked list the temporal list is built from (one row per location x year-group x season), with the scaling of its covariates; inputs carry the wrangling repo's Unillanos distance fix (2026-12-02: 177 point-count records beyond 50 m had been labeled within 50 m), which removed 175 detections and, from the all-species set, 4 species with only such records (Ardea cocoi, Tachyphonus luctuosus, Touit stictopterus, Saltator coerulescens); the fits to 2026-12-02 used the lc2711 inputs (275 species in the all-species set)
msOcc_l_path <- c(`97` = "Derived/Rdata/Model_input/Stacked/msOcc_l_meta_97_dat0212.rds", `271` = "Derived/Rdata/Model_input/Stacked/msOcc_l_meta_271_dat0212.rds")[[Species_set]]
tmsOcc_l_path <- c(`97` = "Derived/Rdata/Model_input/Temporal/tmsOcc_l_meta_97_dat0212.rds", `271` = "Derived/Rdata/Model_input/Temporal/tmsOcc_l_meta_271_dat0212.rds")[[Species_set]]
Scaling_path <- str_replace(msOcc_l_path, "\\.rds$", "_scaling.csv")
## Farm_diversity's landscape metrics (forest = % forest within 300 m, from the land cover matched to the survey year; survey ID to location code), the wrangling repo's site table (silvopasture type per location) and visit table (survey dates)
Lsm_path <- "../Farm_diversity/Derived/Excels/Event_covs_lsm.csv"
Site_covs_path <- "../Ssp-bird-data-wrangling/Derived/Excels/Site_covs.csv"
Event_covs_path <- "../Ssp-bird-data-wrangling/Derived/Excels/Event_covs.csv"
## Landscape canopy cover and woody canopy height in the ring from 50 m out to Ring_radius_m, per surveyed row (written by the scale-of-effect script, which chose 1.5 km), and the canopy-weighted silvopasture cover within 300 m (written by the silvopasture-canopy script)
Fit_covs_path <- "Derived/Excels/Model_inputs/Scale_of_effect_fit_covs.csv"
Ring_radius_m <- 1500
Ssp_canopy_path <- "Derived/Excels/Model_inputs/Ssp_canopy_by_survey.csv"
## Terrain slope and topographic position of each location (written by the terrain script)
Terrain_path <- "Derived/Excels/Model_inputs/Terrain_by_location.csv"
## Canopy cover counted for intensive silvopasture in the 50 m dispersed-tree share of the continuous-land-cover model, as in the grid classifier (user, 2026-11-26)
Iss_canopy_weight <- 0.85
## Grouping for the between / within split of survey date: Farm_num (19 farms; Farm_join_num would join neighbouring farms)
Time_split_group <- "Farm_num"

## Site = physical location; time = year-group x season in chronological order (replicates stay the within-season visits, so closure is the same as in the stacked model)
Site_col <- "Id_survey_no_dc"
Time_cols <- c("Year_grp", "Season")
Time_levels <- c("13-14.Early", "13-14.Late", "16-17.Early", "16-17.Late", "19.Early", "22.Early", "24.Early", "25-26.Early")
## The multi-season models need occupancy covariates in every site x period cell, including periods a location was not surveyed (no detection data there): covariates that describe the period are filled with the period mean, all other time-varying covariates with the location's value from its nearest surveyed period
Period_covs <- "Survey_date"

## Models to fit (formula names below, or smoke / smoke_<name>): from the command line, or, when the script is sourced in RStudio, from Rstudio_sections (empty: sourcing builds the data only)
Rstudio_sections <- "add_split"
## Minutes to wait after building the data and running any smoke tests before the full fits start: staggers two fits launched together (e.g. two factor counts in two RStudio sessions) so their end-of-fit memory peaks do not coincide; 0 = start at once
Start_delay_min <- 0
# A script that sources this one for its data sets Build_data_only <- TRUE first, so no fit starts whatever Rstudio_sections holds; the remote fit runner (run_remote_fits.R) sets Fit_queue, the models of one RStudio background job
run_sections <- if (isTRUE(get0("Build_data_only"))) character(0) else if (!is.null(get0("Fit_queue"))) Fit_queue else if (interactive()) Rstudio_sections else commandArgs(trailingOnly = TRUE)

## Silvopasture cover term: Ssp_cw (canopy-weighted silvopasture in the whole 300 m disc; the fits to 2026-11-27) or Ssp_cw_ring (the same in the ring from 50 to 300 m, without the point's own disc, so the term describes only the land cover around the point count; user, 2026-11-28: deferred to the next big run of fits, especially the interaction models); ring fits' names gain _ring
Ssp_cov <- "Ssp_cw_ring"
## Reference habitat of every habitat factor: "Bosque" (forest; user, 2026-12-18: the report's models, since a pasture reference ties the pooled species-level contrasts and slopes to pasture's, Meta_gradient rows 88 vs 91) or "Pastizales" (pasture; every fit to 2026-12-17); forest-reference fits' names gain _fref
Reference_habitat <- "Bosque"
## Landscape terms in rings (user, 2026-12-16): forest cover in the 50-300 m ring (Forest_ring, from the same polygons as Ssp_cw_ring) and landscape canopy cover and woody canopy height in the ring from Landscape_inner_m out to Ring_radius_m (Cover_300_1500, Height_300_1500), so no landscape term covers the point's own 50 m disc or another term's ring; FALSE keeps the terms of the fits to 2026-12-16 (Forest_300 = forest in the whole 300 m disc, Cover_h1500 / Height_h1500 = the ring from 50 m); the formulas are written with the old names and swapped here, and ring fits' names gain _lr
Landscape_rings <- TRUE
Landscape_inner_m <- 300
Landscape_terms <- if (Landscape_rings) c(Forest_300 = "Forest_ring", Cover_h1500 = paste0("Cover_", Landscape_inner_m, "_", Ring_radius_m), Height_h1500 = paste0("Height_", Landscape_inner_m, "_", Ring_radius_m)) else character(0)
swap_landscape_terms <- \(text) reduce2(names(Landscape_terms), Landscape_terms, \(txt, old, new) str_replace_all(txt, paste0("\\b", old, "\\b"), new), .init = text)
## Formulas, one per model; the habitat contrasts and their interactions are the inferential targets, time is a control
## Habitat-conversion models (moved from the scale-of-effect script, 2026-11-24; their 98-species fits are in Model_output/Temporal/Scale_of_effect/, named soe_<model>): time enters as Year_cont, the mean survey date read as a long-term trend, and landscape canopy cover and woody canopy height as the 1.5 km ring terms
## Model for the habitat-conversion predictions ('full1500', user 2026-11-21): every habitat interaction whose community-level CrI excluded 0 when fitted alone, together in one model: habitat by 1.5 km ring cover (ctx1500), habitat by silvopasture cover within 300 m (Multi_spp_100 row 111) and habitat by rainfall (row 107: silvopasture 0.29 (-0.01, 0.58), P(>0) 0.96; kept although its CrI touches 0, user 2026-11-21). Dropped as unsupported: silvopasture's distance-to-edge slope (row 108: 0.08 (-0.19, 0.36))
## Forest cover within 300 m added to the habitat-conversion model (user, 2026-11-22), so the habitat-specific ssp slopes are estimated holding forest within 300 m fixed: at forest points, at fixed pasture, each extra percentage point of ssp comes with 0.42 fewer points of forest, so without it the forest-point ssp slope can absorb forest loss, which the conversion scenarios (silvopasture replacing pasture only) would inherit. 'full1500_f300' adds one forest slope for all habitats
## Riparian forest indicator added to 'full1500_f300' (user, 2026-11-22): riparian forest points carry most of the high ssp at forest points (mean 14% vs 7.5% at secondary forest points), so the forest-point ssp slope may be picking up forest type; 'full1500_f300_rip' tests whether it shrinks once riparian forest has its own intercept
## Canopy-weighted silvopasture cover within 300 m in place of the area-based ssp (user, 2026-11-23): area-based ssp counts a sparse dispersed-tree stand like a dense one and overstates dispersed-tree canopy about threefold; 'full1500_f300_cw' is 'full1500_f300' with ssp replaced by Ssp_cw (dispersed-tree stands weighted by their imagery tree cover, live fences, intensive silvopasture and isolated-tree crowns at 100%, forage banks excluded), the model the landscape-silvopasture scenario would simulate from. The isolated-tree count is left out until its consistency across farms is judged (user, 2026-11-23)
occ_formulas <- list(
  full1500_f300_rip = ~ Habitat * (Cover_h1500 + ssp + Tot_prec) + Forest_300 + Riparian + Cover_h1500 * Height_h1500 + Dist_open + Dist_inside + Year_cont + Tpi_500 + Elev_dev,
  full1500_f300_cw = ~ Habitat * (Cover_h1500 + Ssp_cw + Tot_prec) + Forest_300 + Cover_h1500 * Height_h1500 + Dist_open + Dist_inside + Year_cont + Tpi_500 + Elev_dev
)
## Additive model with silvopasture split by type, the 278-species base model and the one the number of spatial factors is chosen on (user, 2026-11-24): every term additive, and every covariate the causal diagram requires for the direct effect of local habitat and the effect of silvopasture within 300 m (climate, forest within 300 m, landscape forest, time, the distance to the forest edge, and the spatial factors for unmeasured spatial causes); forest cover within 300 m is held so the silvopasture slope compares silvopasture with pasture rather than with forest, and landscape forest enters as 1.5 km canopy cover by woody canopy height, as in the habitat-conversion models
occ_formulas$add_split <- ~ Habitat_split + Tot_prec + Dist_open + Dist_inside + Ssp_cw + Forest_300 + Cover_h1500 * Height_h1500 + Year_cont + Tpi_500 + Elev_dev
## Habitat-specific trend over time on the DAG base (user, 2026-11-27): kept out of the habitat-conversion models because the time interaction does not change their predictions, but a target in its own right
occ_formulas$add_split_year <- ~ Habitat_split * Year_cont + Tot_prec + Dist_open + Dist_inside + Ssp_cw + Forest_300 + Cover_h1500 * Height_h1500 + Tpi_500 + Elev_dev
## The habitat-by-time model with survey date split into a between-farm part (each farm's mean survey date) and a within-farm part (each survey's deviation from it), to separate change on the same farms from turnover in which farms were surveyed when (user, 2026-12-15; moved here from the forest-point models, where the 2026-12-02 understory-insectivore fit split by location); if the habitat-by-between-farm terms are too weakly estimated, the fallback is Habitat_split * Year_wthin_farm + Year_btwn_farm (the within-farm trend is the one the question needs by habitat)
occ_formulas$add_split_year_farm <- ~ Habitat_split * (Year_btwn_farm + Year_wthin_farm) + Tot_prec + Dist_open + Dist_inside + Ssp_cw + Forest_300 + Cover_h1500 * Height_h1500 + Tpi_500 + Elev_dev
## Fallback for the between/within-farm model (user, 2026-12-15): only the within-farm trend varies by habitat, the between-farm trend is one community-wide control term per species
occ_formulas$add_split_year_farm_wthin <- ~ Habitat_split * Year_wthin_farm + Year_btwn_farm + Tot_prec + Dist_open + Dist_inside + Ssp_cw + Forest_300 + Cover_h1500 * Height_h1500 + Tpi_500 + Elev_dev
## The report's time model (user, 2026-12-18 night): the fallback plus a species-level random intercept for survey period, after the period posterior predictive check found period-level occupancy shocks a linear trend cannot absorb (97-species test, Meta_gradient row 93: period variance about 1 on the logit scale, WAIC 149 lower, slopes nearly unchanged); the between-farm trend stays a control without habitat interaction (user)
occ_formulas$add_split_year_farm_wthin_prd <- ~ Habitat_split * Year_wthin_farm + Year_btwn_farm + Tot_prec + Dist_open + Dist_inside + Ssp_cw + Forest_300 + Cover_h1500 * Height_h1500 + Tpi_500 + Elev_dev + (1 | Period)
## The report's time model after the time DAG (user, 2026-12-20): silvopasture as one habitat (live fence has only 6-7 locations after 2019), the riparian forest indicator added because River confounds every time estimand and the riparian share of forest locations varies 28-75% across year groups (additive: the DAG needs River adjusted for, not a riparian-specific trend), and no between-farm date term (a confounded cross-farm comparison, not a trend; row 96: -0.20 [-0.59, 0.17])
occ_formulas$add_year_wthin_rip_prd <- ~ Habitat * Year_wthin_farm + Riparian + Tot_prec + Dist_open + Dist_inside + Ssp_cw + Forest_300 + Cover_h1500 * Height_h1500 + Tpi_500 + Elev_dev + (1 | Period)
## Its non-spatial twin with a farm random intercept in place of the spatial factors (user, 2026-12-20: the two compete for the same between-farm variation)
occ_formulas$add_year_wthin_rip_prd_farm <- ~ Habitat * Year_wthin_farm + Riparian + Tot_prec + Dist_open + Dist_inside + Ssp_cw + Forest_300 + Cover_h1500 * Height_h1500 + (1 | Period) + (1 | Farm_num)
## The non-spatial twin with a riparian-specific within-farm trend (user, 2026-12-20): Riparian:Year_wthin_farm is the riparian minus non-riparian forest slope; a check, since riparian labels at resurveyed locations also come from the 2024-26 water-body field records, so the slope can carry labeling changes as well as a trend
occ_formulas$add_year_wthin_ripyr_prd_farm <- ~ Habitat * Year_wthin_farm + Riparian * Year_wthin_farm + Tot_prec + Dist_open + Dist_inside + Ssp_cw + Forest_300 + Cover_h1500 * Height_h1500 + Tpi_500 + Elev_dev + (1 | Period) + (1 | Farm_num)
## The non-spatial twin (Meta_gradient row 98) plus topographic position at 500 m (user, 2026-12-20): the time DAG's TopoPos node, valley vs ridge microclimate, a cause of local habitat, forest within 300 m, landscape canopy, distance to edge, rivers and occupancy, so every estimand's adjustment set needs it; slope keeps only its land-use arrows, which the land-cover covariates close, so it is not in the model (it replaces a slope fit built but never run); one term on the 97 species, compared with row 98 itself
occ_formulas$add_year_wthin_rip_prd_farm_tpi <- ~ Habitat * Year_wthin_farm + Riparian + Tpi_500 + Tot_prec + Dist_open + Dist_inside + Ssp_cw + Forest_300 + Cover_h1500 * Height_h1500 + (1 | Period) + (1 | Farm_num)
## The same plus within-farm elevation deviation (user, 2026-12-20): option (b) of the elevation question, the part of elevation that rainfall (constant within farms) and the farm random intercept cannot absorb; rests largely on La rosania 1
occ_formulas$add_year_wthin_rip_prd_farm_tpi_elev <- ~ Habitat * Year_wthin_farm + Riparian + Tpi_500 + Elev_dev + Tot_prec + Dist_open + Dist_inside + Ssp_cw + Forest_300 + Cover_h1500 * Height_h1500 + (1 | Period) + (1 | Farm_num)
## The DAG base model with silvopasture as one habitat (user, 2026-12-05), so silvopasture's contrasts with pasture and forest are estimated directly rather than averaged over the two types
## Additive model with silvopasture split by type and forest split into non-riparian and riparian forest (user, 2026-12-15): no habitat interactions, so each habitat's contrast is a single coefficient; the only interaction is the scale-of-effect pair
occ_formulas$add_split_rip <- ~ Habitat_split_rip + Tot_prec + Dist_open + Dist_inside + Ssp_cw + Forest_300 + Cover_h1500 * Height_h1500 + Year_cont + Tpi_500 + Elev_dev
## The same with the species-level period random intercept (user, 2026-12-20), replacing rows 89 and 95 for the report's habitat figure, species effects, NMDS and traits
occ_formulas$add_split_rip_prd <- ~ Habitat_split_rip + Tot_prec + Dist_open + Dist_inside + Ssp_cw + Forest_300 + Cover_h1500 * Height_h1500 + Year_cont + Tpi_500 + Elev_dev + (1 | Period)
occ_formulas$add <- ~ Habitat + Tot_prec + Dist_open + Dist_inside + Ssp_cw + Forest_300 + Cover_h1500 * Height_h1500 + Year_cont + Tpi_500 + Elev_dev
## Habitat by surrounding silvopasture on the DAG base (user, 2026-12-16): whether the effect of silvopasture canopy in the 50-300 m ring differs by habitat, with only the base model's adjustment set (the habitat-conversion model adds habitat by landscape cover and by rainfall for its scenario predictions, which this question does not need)
occ_formulas$add_split_hab_ssp <- ~ Habitat_split * Ssp_cw + Tot_prec + Dist_open + Dist_inside + Forest_300 + Cover_h1500 * Height_h1500 + Year_cont + Tpi_500 + Elev_dev
## The same with the riparian forest indicator and the species-level period random intercept (user, 2026-12-21): the simplified DAG needs River for every estimand, habitat x silvopasture within 300 m included, and the period intercept matches the other final fits
occ_formulas$add_split_hab_ssp_rip_prd <- ~ Habitat_split * Ssp_cw + Riparian + Tot_prec + Dist_open + Dist_inside + Forest_300 + Cover_h1500 * Height_h1500 + Year_cont + Tpi_500 + Elev_dev + (1 | Period)
## Habitat-conversion model with silvopasture split by type (user, 2026-11-27): every habitat interaction of 'full1500_f300_cw' except time, with live fence and dispersed trees each given their own slopes; fitted first, with the unsplit 'full1500_f300_cw' as the fallback if it proves too complex to converge
occ_formulas$full1500_f300_cw_split <- ~ Habitat_split * (Cover_h1500 + Ssp_cw + Tot_prec) + Forest_300 + Cover_h1500 * Height_h1500 + Dist_open + Dist_inside + Year_cont + Tpi_500 + Elev_dev
## Continuous-land-cover version of the split habitat-conversion model (user, 2026-11-27, on the corrected digitization; a first version on 2026-11-25 ran before the corrections): the habitat labels replaced by the 50 m disc shares of forest, live fence and dispersed-tree canopy (plus intensive silvopasture), each with the interactions the labels have, other land cover as a main effect, pasture the reference, and the distance hinge split at the forest edge by geometry
occ_formulas$full1500_f300_cw_lc50 <- ~ (Forest_50 + Lf_50 + Dtiss_50) * (Cover_h1500 + Ssp_cw + Tot_prec) + Other_50 + Forest_300 + Cover_h1500 * Height_h1500 + Dist_open_geom + Dist_inside_geom + Year_cont + Tpi_500 + Elev_dev
## Terrain terms in every formula but the logged non-spatial twins (rows 98, 100 and 101): topographic position and within-farm elevation, both required by the time DAG for every estimand (user, 2026-12-20; Meta_gradient row 101); fit names gain _terr
## Swap in the chosen silvopasture cover term (the formulas are written with Ssp_cw)
occ_formulas <- map(occ_formulas, \(f) as.formula(swap_landscape_terms(str_replace_all(deparse1(f), "\\bSsp_cw\\b", Ssp_cov))))
## Forest in detection, chosen by run argument (user, 2026-12-02; detectability may be as high at the forest edge as in the open): none = Forest_bin from the habitat label (every fit to 2026-12-01); 'fbin<depth>' (e.g. fbin0) = Forest_bin from geometry, 1 only where the point lies more than <depth> m inside a digitized forest polygon; 'fedge<depth>' (e.g. fedge10) = three levels, open (non-forest label, the reference), forest edge (forest label, at most <depth> m inside the polygon or outside it) and forest interior, as two indicators
Forest_det_arg <- str_subset(run_sections, "^(fbin|fedge)[0-9]+$")
stopifnot(length(Forest_det_arg) <= 1)
Forest_det_def <- if (length(Forest_det_arg)) str_extract(Forest_det_arg, "^[a-z]+") else "label"
Forest_det_depth_m <- if (length(Forest_det_arg)) as.numeric(str_extract(Forest_det_arg, "[0-9]+$")) else NA
## Models fitted without spatial factors (tMsPGOcc: not range-clipped, so 2.9% of species x location cells outside a species' range enter as non-detections), each with a farm random intercept instead
Nonspatial_models <- c("add_year_wthin_rip_prd_farm", "add_year_wthin_ripyr_prd_farm", "add_year_wthin_rip_prd_farm_tpi", "add_year_wthin_rip_prd_farm_tpi_elev")
## Fit name: model, then the factor count, _inits when the loadings start from the earlier fit (neither for non-spatial fits, which end in _nsp), _ring for the ring silvopasture cover, _lr for the landscape rings, _terr for the terrain terms (models whose name already says tpi excepted), _fbin<depth> or _fedge<depth> for the forest detection terms, _pr for the inverse-gamma(1, 0.1) variance priors, _fref for the forest reference and _short for the shorter chains
fit_tag <- \(model) paste0(model, if (!model %in% Nonspatial_models) paste0("_f", N_factors, if (Lambda_start == "earlier_fit") "_inits"), if ("Ssp_cw_ring" %in% all.vars(occ_formulas[[model]])) "_ring", if ("Forest_ring" %in% all.vars(occ_formulas[[model]])) "_lr", if (all(c("Tpi_500", "Elev_dev") %in% all.vars(occ_formulas[[model]])) && !str_detect(model, "tpi")) "_terr", if (length(Forest_det_arg)) paste0("_", Forest_det_arg), if (Variance_prior == "ig1") "_pr", if (Reference_habitat == "Bosque") "_fref", if (model %in% Nonspatial_models) "_nsp", if (Chain_length == "short") "_short")
det.formula <- if (Forest_det_def == "fedge") {
  ~ Forest_edge + Forest_interior + Pc_start + I(Pc_start^2) + Prob_breed + Sampling_day_log + (1 | Collector_team_num)
} else {
  ~ Forest_bin + Pc_start + I(Pc_start^2) + Prob_breed + Sampling_day_log + (1 | Collector_team_num)
}

## MCMC settings: 60,000 iterations, 30,000 burn-in, thinned by 75 (400 kept per chain); the species x site x period posterior arrays (z, psi, likelihood) are 3.6x the stacked size, and at 3,000 kept samples assembling them exceeded R's 18 GB memory limit (2026-10-30)
batch.length <- 25
mcmc_long <- list(n.batch = 2400, n.burn = 30000, n.thin = 75, n.chains = 3)
## Shorter chains for screening runs such as choosing the number of factors: 24,000 iterations, 12,000 burn-in, thinned by 30 (still 400 kept per chain), 40% of the full length; row 107 refitted at this length matched it (all community coefficients within 0.08 posterior SD, max community Rhat 1.04), as in the scale-of-effect fits; "short" adds _short to the fit name
mcmc_short <- list(n.batch = 960, n.burn = 12000, n.thin = 30, n.chains = 3)
Chain_length <- "long"
n.neighbors <- 5
## Priors: spOccupancy's defaults except the spatial range (effective range 23-25 km) and, with Variance_prior "ig1", inverse-gamma(1, 0.1) on every among-species variance (occupancy and detection) and the collector-team random-effect variance (user, 2026-12-03): the default inverse-gamma(0.1, 0.1) puts two thirds of its mass on among-species SDs above 3 on the logit scale; "default" keeps inverse-gamma(0.1, 0.1) (every fit to 2026-12-03); the community-level means keep the default Normal(0, variance 2.72); ig1 fits' names gain _pr
Variance_prior <- "ig1"
priors <- c(list(phi.unif = list(3 / 25e3, 3 / 23e3)), if (Variance_prior == "ig1") list(tau.sq.beta.ig = list(1, 0.1), tau.sq.alpha.ig = list(1, 0.1), sigma.sq.p.ig = list(1, 0.1), sigma.sq.psi.ig = list(1, 0.1)))
ar1 <- FALSE
## Spatial factors: 2 for the 98 species (with 3, factor 2 emptied even when started informative; Multi_spp_100 row 110); 2 for the 278 species (Meta_gradient rows 79-82, 2026-11-26): once mirror-image chains are sign-aligned both factors are informative and converged, and the 3- and 4-factor fits carry the same second axis rotated across their extra factors, with no informative third axis
N_factors <- 2
## Anchor species: spOccupancy fixes the first N_factors species' loadings (1 on their own factor, 0 on later factors) to identify the factors, so they should be common, well-detected species with contrasting habitat use; they move to the front in this order, the rest keep the data list's order, and species beyond N_factors have no effect. Tyrannus melancholicus and Manacus manacus lead the data list (the wrangling script's Order_meta), so the 2-factor fits keep their anchors; Sturnella magna is the pasture species (detected at 43% of pasture location-periods, 3% of forest), Momotus momota and Mesembrinibis cayennensis forest species, Thraupis episcopus a silvopasture-leaning species (user, 2026-11-24)
Anchor_species <- c("Tyrannus_melancholicus", "Manacus_manacus", "Sturnella_magna", "Milvago_chimachima", "Crotophaga_ani", "Momotus_momota", "Thraupis_episcopus", "Mesembrinibis_cayennensis")
## Loadings starting values: "earlier_fit" starts factors 1-2 at an earlier fit's posterior-mean loadings, species that fit lacked and factors beyond 2 at 0; "zero" is spOccupancy's default (all free loadings at 0). spOccupancy uses the same loadings start in every chain, so from "zero" each chain's early path decides the sign of a factor whose anchor loads weakly, and chains can settle in mirror-image modes (the 278-species factor screen, where both anchors load weakly); starting every chain at sign-aligned loadings keeps them in one mode
## 98 species: the 2-factor signed-distance fit (row 90), where factor 2 was informative, because 2-factor runs started at 0 often collapsed it (Jeff Doser's remedy for loadings that won't converge). 278 species: the 2-factor add_split short fit with its chains sign-aligned to the majority mode (Meta_gradient row 82), written on the laptop from the loadings extracted on the remote (2026-11-26), so it has no source fit here. From 2026-12-20 (user) the 271-species fits start at the loadings of Meta_gradient row 96 (the habitat-by-within-farm-date model), extracted on the remote, where the full fit is
Lambda_start <- "earlier_fit"
Lambda_source_path <- c(`97` = "Derived/Rdata/Model_output/Temporal/Occ_mod_98spp_prec_nofarm_long_f2_2026-11-05.rds", `271` = "Derived/Rdata/Model_output/Temporal/Occ_mod_271spp_add_split_year_farm_wthin_prd_f2_inits_ring_lr_pr_fref_2026-12-19.rds")[[Species_set]]
Lambda_inits_path <- c(`97` = "Derived/Rdata/Model_output/Temporal/Loadings/lambda_inits_prec_nofarm_long_f2.rds", `271` = "Derived/Rdata/Model_output/Temporal/Loadings/lambda_inits_271spp_add_split_year_farm_wthin_prd_f2.rds")[[Species_set]]
## Settings passed to fit_temporal() (spOcc_fns.R); every fit is seeded so a rerun reproduces its draws exactly
fit_settings <- list(det.formula = det.formula, priors = priors, n.neighbors = n.neighbors, n.factors = N_factors, batch.length = batch.length, ar1 = ar1, mcmc = if (Chain_length == "short") mcmc_short else mcmc_long, out_dir = "Derived/Rdata/Model_output/Temporal", seed = 20261107)

## Forest-point groups ----
## Forest-point occupancy models for groups of conservation concern (last section; ported from the Fd-pd repo's 02_Guild_occupancy.R 2026-12-06, merged here from Forest_occupancy.R 2026-12-15): all species detected at forest points and the understory insectivores, fitted to forest points only on this script's all-species data
Forest_out_dir <- "Derived/Rdata/Model_output/Temporal/Forest_groups"
## Groups: all species with at least Forest_all_min_detections within-season replicate visits with a detection at forest points (user, 2026-12-03: membership by detections, so forest specialization can stay a trait in the post-hoc model; the Fd-pd fits used 5 = 134 species, and a refit with every species detected at forest points is planned, user 2026-12-06), and the understory insectivores, flagged in the Fd-pd repo's membership table (01b_Service_guilds.R: invertivore diet share >= 40%, Parker et al. strata including ground or understory, first-listed Parker habitat forest, at least 1 forest-point detection, minus hand-curated removals)
Forest_all_min_detections <- 1
Membership_path <- "../Fd-pd/Derived/Guild_membership.csv"
Group_factors <- c(Forest_all = 1, Understory_insect = 1)
## Anchors (one per factor): for all species a well-detected forest resident, Manacus manacus (313 of its 321 detections at forest points; user, 2026-12-03); for the understory insectivores a core understory resident (Parker stratum U only) detected at 40% of forest locations, rather than the edge and shrub generalist Todirostrum cinereum the all-habitat loadings pick (user, 2026-12-01)
Anchors <- list(Forest_all = "Manacus_manacus", Understory_insect = "Cercomacroides_tyrannina")
## Loadings starts, so every chain starts in the same sign mode: for all species the posterior-mean loadings of the 134-species 1.5 km short fit (chains agree in sign; species that fit lacked start at 0); none for the understory insectivores (spOccupancy's default)
Loadings_start <- list(Forest_all = "Derived/Rdata/Model_output/Temporal/Loadings/lambda_inits_134spp_Forest_all_f1.rds")
## Breeding curve in detection: the understory insectivores take the invertivores' curve (Fd-pd's 01c_Guild_breeding.R, Moreno-Palacios et al. trophic guilds; logit scale, standardized); all species keep the primary model's community-wide curve, re-standardized over the forest cells
Breeding_guild <- c(Understory_insect = "Invertebrate")
Guild_breeding_path <- "../Fd-pd/Derived/Guild_prob_breed.csv"
## Spatial range prior (user, 2026-12-02): effective range uniform 0.5-66 km instead of the primary model's 23-25 km, so each group's fit estimates its own range; fit names gain _phi<upper km>
Phi_range_km <- c(0.5, 66)
Forest_level <- "Bosque"
## Forest model: the primary model without the terms constant in forest, plus the riparian-forest indicator (riparian points carry most of the silvopasture cover at forest points) and the tallest canopy within 50 m (Canopy_height_m, woody-vegetation layer matched to survey year; a stand-maturity proxy the all-habitat model cannot use because habitat labels explain most of it); silvopasture in the 50-300 m ring. Collinearity at the 265 surveyed forest location-periods (2026-12-01): |r| <= 0.60, VIF <= 2.3
## Rainfall stands for the whole elevation-climate gradient: at Meta forest points elevation correlates 0.95 with rainfall and -1.00 with mean temperature, so neither can enter beside it
Forest_formula <- ~ Dist_inside + Forest_300 + Ssp_cw_ring + Cover_h1500 * Height_h1500 + Canopy_height_m + Riparian + Tot_prec + Year_cont
## For all species (user, 2026-12-03) point placement enters as an edge indicator (reference: interior), so the silvopasture slope is adjusted for edge points, which have slightly more silvopasture nearby; depth inside the forest then counts only beyond the edge zone, so the indicator is a step at the edge and depth a slope among interior points. At the 105 forest locations: 38 edge locations, r(edge, depth beyond the edge zone) = -0.51, VIF 1.7 and 2.9; wider edge zones become collinear with depth (r = -0.81 at 30 m)
Forest_formula_group <- list(Forest_all = ~ Edge + Depth_beyond_edge + Forest_300 + Ssp_cw_ring + Cover_h1500 * Height_h1500 + Canopy_height_m + Riparian + Tot_prec + Year_cont)
## The landscape rings swapped in, as for the all-sites formulas
Forest_formula <- as.formula(swap_landscape_terms(deparse1(Forest_formula)))
Forest_formula_group <- map(Forest_formula_group, \(f) as.formula(swap_landscape_terms(deparse1(f))))
## Edge zone: forest-labeled points outside the forest polygon (37 of 265 surveyed forest location-periods, up to 40 m outside) or at most this far inside it
Edge_depth_m <- 5
## A forest-edge indicator was tried in detection and dropped (user, 2026-12-02): community mean -0.04 [-0.36, 0.27], no species with a CrI excluding 0
Forest_det_formula <- ~ Pc_start + I(Pc_start^2) + Prob_breed + Sampling_day_log + (1 | Collector_team_num)
## Continuous covariates re-standardized over the surveyed forest cells, so intercepts describe an average forest point (Prob_breed is standardized over the subset by swap_breeding; the scale-of-effect ring covariates are added to the list when built)
Forest_rescale_occ <- swap_landscape_terms(c("Dist_inside", "Depth_beyond_edge", "Forest_300", "Ssp_cw_ring", "Cover_h1500", "Height_h1500", "Canopy_height_m", "Tot_prec", "Year_cont"))
Forest_rescale_det <- c("Pc_start", "Sampling_day_log")
Canopy_rings_path <- "Derived/Excels/Scale_of_effect/Canopy_height_rings_by_location.csv"
Raster_years <- c(2013, 2014, 2016, 2017, 2019, 2022, 2024)
## Run arguments: a group name fits that group's model; with soe<radius> (e.g. soe1000, soe0 = no landscape canopy term) the scale-of-effect variants instead (user, 2026-12-02; 1.5 km chosen, 2026-12-03); 'short' uses the short chains; 'smoke_<group>' a 10-batch, 1-chain dimension check, nothing saved
Forest_soe_radii_m <- as.numeric(str_remove(str_subset(run_sections, "^soe[0-9]+$"), "^soe"))
Forest_short <- "short" %in% run_sections
Forest_smoke_groups <- intersect(str_remove(str_subset(run_sections, "^smoke_"), "^smoke_"), names(Group_factors))
Forest_run_groups <- union(intersect(run_sections, names(Group_factors)), Forest_smoke_groups)
## Stop on a run argument that matches no model, group or option, so a misspelled or unwired model fails here instead of finishing without fitting anything
Unknown_sections <- setdiff(run_sections, c(names(occ_formulas), names(Group_factors), "smoke", "short")) %>% str_subset("^(smoke_.+|soe[0-9]+|fbin[0-9]+|fedge[0-9]+)$", negate = TRUE)
if (length(Unknown_sections)) stop("Unknown run argument(s): ", paste(Unknown_sections, collapse = ", "))

# Build the temporal list ----
# Reshape the stacked list (rows = site x time) into the multi-season format of the vignette's hbefTrends data: y is species x site x time x replicate, site-constant occupancy covariates are site vectors, time-varying ones are site x time matrices, detection covariates are site x time x replicate arrays, and coords has one row per site; built once, then read from disk
msOcc_l <- readRDS(msOcc_l_path)
if (file.exists(tmsOcc_l_path)) {
  tmsOcc_l <- readRDS(tmsOcc_l_path)
  # Stop if the saved temporal list was built from a different stacked list (e.g. msOcc_l_path was changed but tmsOcc_l_path was not renamed)
  if (!identical(dimnames(tmsOcc_l$y)[[1]], dimnames(msOcc_l$y)[[1]]) || sum(tmsOcc_l$y, na.rm = TRUE) != sum(msOcc_l$y, na.rm = TRUE)) stop("'", tmsOcc_l_path, "' does not match '", msOcc_l_path, "' (different species or detections); give tmsOcc_l_path a new name so the temporal list is rebuilt")
  if (is.null(tmsOcc_l$range.ind) && any(msOcc_l$range.ind == 0)) message("Saved temporal list has no range.ind (built before clipping was added): spatial fits from it are unclipped")
} else {
  oc <- msOcc_l$occ.covs
  ## Site and period of every stacked row
  Site_levels <- sort(unique(oc[[Site_col]]))
  site_i <- match(oc[[Site_col]], Site_levels)
  time_i <- match(do.call(paste, c(oc[Time_cols], sep = ".")), Time_levels)
  stopifnot(!anyNA(time_i), !anyDuplicated(cbind(site_i, time_i)))
  n_site <- length(Site_levels); n_time <- length(Time_levels); n_rep <- dim(msOcc_l$y)[3]
  ## Detections: species x site x period x replicate, NA where a location was not surveyed in a period
  y <- array(NA_real_, c(dim(msOcc_l$y)[1], n_site, n_time, n_rep), dimnames = list(dimnames(msOcc_l$y)[[1]], Site_levels, Time_levels, NULL))
  for (k in seq_len(n_rep)) for (s in seq_len(dim(y)[1])) y[s, , , k][cbind(site_i, time_i)] <- msOcc_l$y[s, , k]
  ## Occupancy covariates: constant within every site -> site vector, otherwise numeric site x time matrix with unsurveyed cells filled (Period_covs with the period mean, others with the location's value from its nearest surveyed period, ties going to the earlier period); text columns and varying factors (row IDs, the time columns) are dropped
  occ_covs <- oc %>% select(-all_of(c(Site_col, Time_cols))) %>% as.list() %>%
    imap(function(v, nm) {
      if (!is.numeric(v) && !is.factor(v)) return(NULL)
      if (all(tapply(seq_along(v), site_i, function(r) n_distinct(v[r]) == 1))) return(v[match(seq_len(n_site), site_i)])
      if (!is.numeric(v)) return(NULL)
      m <- matrix(NA_real_, n_site, n_time, dimnames = list(Site_levels, Time_levels))
      m[cbind(site_i, time_i)] <- v
      # Only the unsurveyed cells take the period mean, so locations surveyed at a different date from the rest of their period keep their own date
      if (nm %in% Period_covs) return(ifelse(is.na(m), matrix(colMeans(m, na.rm = TRUE), n_site, n_time, byrow = TRUE), m))
      fill_nearest_period(m)
    }) %>% compact()
  ## Detection covariates: stacked row x replicate tables -> site x time x replicate arrays, kept only where the survey happened; Y/N text coded 1/0 because arrays must be numeric, and covariates with no values at all (Pc_duration: constant 10 min, so scaling gave NaN) are dropped
  det_covs <- msOcc_l$det.covs %>% keep(~ !all(is.na(as.matrix(.x)))) %>%
    map(function(tbl) {
      m <- as.matrix(tbl); if (is.character(m)) m <- (m == "Y") * 1
      a <- array(NA_real_, c(n_site, n_time, n_rep), dimnames = list(Site_levels, Time_levels, NULL))
      for (k in seq_len(n_rep)) a[cbind(site_i, time_i, k)] <- m[, k]
      a[is.na(y[1, , , ])] <- NA
      a
    })
  ## One coordinate pair per location
  coords <- apply(msOcc_l$coords, 2, function(col) tapply(col, site_i, mean))
  rownames(coords) <- Site_levels
  ## Range clipping: species x location (the stacked list's range.ind is one column per stacked row, and the range maps do not change between periods)
  range_ind <- t(apply(msOcc_l$range.ind, 1, function(v) tapply(v, site_i, max)))
  dimnames(range_ind) <- list(rownames(msOcc_l$range.ind), Site_levels)
  tmsOcc_l <- list(y = y, occ.covs = occ_covs, det.covs = det_covs, coords = coords, range.ind = range_ind)
  ## Checks: same data as the stacked list, and consistent site order and NA pattern
  stopifnot(
    sum(tmsOcc_l$y, na.rm = TRUE) == sum(msOcc_l$y, na.rm = TRUE),
    sum(!is.na(tmsOcc_l$y)) == sum(!is.na(msOcc_l$y)),
    identical(dimnames(tmsOcc_l$y)[[2]], rownames(tmsOcc_l$coords)),
    all(map_lgl(tmsOcc_l$det.covs, ~ identical(is.na(.x), is.na(tmsOcc_l$y[1, , , ])))),
    all(map_lgl(tmsOcc_l$occ.covs, ~ NROW(.x) == n_site)),
    !anyNA(unlist(tmsOcc_l$occ.covs)),
    # Clipping is the same in every stacked row of a location, and no species is detected where it is clipped
    all(t(apply(msOcc_l$range.ind, 1, function(v) tapply(v, site_i, min))) == range_ind),
    sum(y[array(range_ind, dim(y)) == 0], na.rm = TRUE) == 0
  )
  dir.create(dirname(tmsOcc_l_path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(tmsOcc_l, tmsOcc_l_path)
}
# Occupancy covariates of the model set ----
### Built on every run rather than stored in the list, which predates them: hinge-coded distance, the silvopasture slope column, forest cover within 300 m, silvopasture split by type, and (for lists built before 2026-11-09) the mean survey date
oc <- tmsOcc_l$occ.covs
Stacked_oc <- msOcc_l$occ.covs
Site_levels <- sort(unique(Stacked_oc[[Site_col]]))
Stacked_period <- do.call(paste, c(Stacked_oc[Time_cols], sep = "."))
to_site_period <- \(v, fill = "nearest") site_period_matrix(v, Stacked_oc[[Site_col]], Stacked_period, Site_levels, Time_levels, fill)
# The layout must reproduce the list's own ssp matrix
stopifnot(identical(dimnames(tmsOcc_l$y)[[2]], as.character(Site_levels)), isTRUE(all.equal(unname(to_site_period(Stacked_oc$ssp)), unname(oc$ssp))))

## Hinge terms from raw metres, assigned by habitat label (Habitat is one value per location, Dist_forest a location x period matrix, so the label is recycled down the period columns)
Dist_scaling <- filter(read_csv(Scaling_path, show_col_types = FALSE), Process == "occupancy", Covariate == "Dist_forest")
Dist_m <- oc$Dist_forest * Dist_scaling$SD + Dist_scaling$Mean
Is_forest <- matrix(oc$Habitat == "Bosque", nrow(Dist_m), ncol(Dist_m))
oc[c("Dist_open", "Dist_inside")] <- hinge_distance(Dist_m, Is_forest, Dist_scaling$SD)
stopifnot(all(oc$Dist_open[Is_forest] == 0), all(oc$Dist_inside[!Is_forest] == 0))

## Forest cover within 300 m, scaled over the surveyed location-periods like the other covariates
Forest_raw <- tibble(Id_survey = as.character(Stacked_oc$Id_survey), Year_grp = Stacked_oc$Year_grp) %>%
  left_join(distinct(read_csv(Lsm_path, show_col_types = FALSE), Id_survey, Year_grp, forest), by = c("Id_survey", "Year_grp"), relationship = "many-to-one") %>%
  pull(forest)
stopifnot(!anyNA(Forest_raw))
oc$Forest_300 <- to_site_period((Forest_raw - mean(Forest_raw)) / sd(Forest_raw))

## Silvopasture split into live fence and dispersed trees, one value per location
Split_rows <- split_ssp(Stacked_oc$Habitat, Stacked_oc$Id_survey, Lsm_path, Site_covs_path)
stopifnot(all(tapply(Split_rows, Stacked_oc[[Site_col]], n_distinct) == 1))
oc$Habitat_split <- Split_rows[match(Site_levels, Stacked_oc[[Site_col]])]
stopifnot(identical(oc$Habitat_split %in% c("Live_fence", "Dispersed_trees"), as.character(oc$Habitat) == "Ssp"))
## The chosen reference habitat first (Habitat_split_rip below inherits this order)
oc$Habitat <- relevel(factor(oc$Habitat), Reference_habitat)
oc$Habitat_split <- relevel(oc$Habitat_split, Reference_habitat)

## Mean survey date in decimal years, as 01_Wrangling_ms.R now builds it, scaled over the surveyed location-periods; unsurveyed cells take the period mean
if (is.null(oc$Survey_date)) {
  Date_raw <- tibble(Id_survey = as.character(Stacked_oc$Id_survey), Year_grp = Stacked_oc$Year_grp, Season = Stacked_oc$Season) %>%
    left_join(survey_dates(read_csv(Event_covs_path, show_col_types = FALSE)) %>% mutate(Id_survey = as.character(Id_survey)), by = c("Id_survey", "Year_grp", "Season"), relationship = "one-to-one") %>%
    pull(Survey_date)
  stopifnot(!anyNA(Date_raw))
  oc$Survey_date <- to_site_period((Date_raw - mean(Date_raw)) / sd(Date_raw), fill = "period_mean")
}
## The same mean survey date under the name the habitat-context models use (the long-term time trend)
oc$Year_cont <- oc$Survey_date
## Mean survey date split into between- and within-farm parts, on the same scale (SDs of survey date); the farm means are taken over the surveyed location-periods only
stopifnot(!is.null(oc[[Time_split_group]]), is.null(dim(oc[[Time_split_group]])))
Surveyed_cells <- apply(!is.na(tmsOcc_l$y[1, , , , drop = FALSE]), 2:3, any)
oc[c("Year_btwn_farm", "Year_wthin_farm")] <- split_time_wthin_btwn(oc$Year_cont, oc[[Time_split_group]], matrix(Surveyed_cells, nrow(oc$Year_cont)))

## Landscape canopy cover and woody canopy height in the 1.5 km ring, scaled over the surveyed location-periods; a ring with no canopy has no woody canopy height and takes the mean (0 once scaled), leaving its zero cover to the cover term
Row_keys <- tibble(Id_survey = as.character(Stacked_oc$Id_survey), Year_grp = as.character(Stacked_oc$Year_grp), Season = as.character(Stacked_oc$Season))
Ring_raw <- Row_keys %>%
  left_join(read_csv(Fit_covs_path, col_types = cols(Id_survey = "c", Year_grp = "c", Season = "c")) %>% filter(Radius_m == Ring_radius_m), by = c("Id_survey", "Year_grp", "Season"), relationship = "one-to-one")
stopifnot(!anyNA(Ring_raw$Cover_pct))
scale_rows <- \(x) replace_na((x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE), 0)
oc[[paste0("Cover_h", Ring_radius_m)]] <- to_site_period(scale_rows(Ring_raw$Cover_pct))
oc[[paste0("Height_h", Ring_radius_m)]] <- to_site_period(scale_rows(Ring_raw$Height_m))
## The same pair in the ring from Landscape_inner_m (the landscape-ring terms)
stopifnot(!anyNA(Ring_raw[[paste0("Cover_pct_in", Landscape_inner_m)]]))
oc[[paste0("Cover_", Landscape_inner_m, "_", Ring_radius_m)]] <- to_site_period(scale_rows(Ring_raw[[paste0("Cover_pct_in", Landscape_inner_m)]]))
oc[[paste0("Height_", Landscape_inner_m, "_", Ring_radius_m)]] <- to_site_period(scale_rows(Ring_raw[[paste0("Height_m_in", Landscape_inner_m)]]))

## Riparian forest indicator, one value per location
oc$Riparian <- to_site_period(riparian_forest(Stacked_oc$Habitat, Stacked_oc$Id_survey, Lsm_path, Site_covs_path))
## Topographic position at 500 m, one value per location, set to 0 on flat ground (relief < 3 m), where it is within FABDEM's error (see the terrain script), untransformed (roughly symmetric: 10th-90th percentile about -8 to 6 m; two hilltop pasture points on La rosania 1 at +26 and +32 m), scaled over the surveyed location-periods
Terrain_raw <- tibble(Id_survey_no_dc = as.character(Stacked_oc$Id_survey_no_dc)) %>%
  left_join(read_csv(Terrain_path, col_types = cols(Id_survey_no_dc = "c")), by = "Id_survey_no_dc", relationship = "many-to-one")
stopifnot(!anyNA(Terrain_raw$Tpi_500_m))
oc$Tpi_500 <- to_site_period(scale_rows(Terrain_raw$Tpi_500_m))
## Within-farm elevation deviation: the location's FABDEM elevation minus the mean over its farm's locations, scaled over the surveyed location-periods
Elev_loc_m <- to_site_period(Terrain_raw$Dem_elev_m)[, 1]
Elev_dev_m <- matrix(Elev_loc_m - ave(Elev_loc_m, oc$Farm_num), nrow(oc$Tpi_500), ncol(oc$Tpi_500))
oc$Elev_dev <- (Elev_dev_m - mean(Elev_dev_m[Surveyed_cells])) / sd(Elev_dev_m[Surveyed_cells])
## Habitat with silvopasture split by type and forest split into non-riparian forest (Bosque) and riparian forest (Habitat_sub == "Ripario" in the wrangling repo's Site_covs.csv), one value per location
stopifnot(all(oc$Riparian == oc$Riparian[, 1]))
oc$Habitat_split_rip <- factor(if_else(oc$Riparian[, 1] == 1, "Riparian", as.character(oc$Habitat_split)), levels = c(levels(oc$Habitat_split), "Riparian"))
print(table(oc$Habitat_split_rip))

## Canopy-weighted silvopasture cover within 300 m, scaled over the surveyed location-periods
Ssp_cw_raw <- Row_keys %>%
  left_join(read_csv(Ssp_canopy_path, col_types = cols(Id_survey = "c", Year_grp = "c")) %>% select(Id_survey, Year_grp, Ssp_cw, Ssp_cw_ring, Forest_ring), by = c("Id_survey", "Year_grp"), relationship = "many-to-one")
stopifnot(!anyNA(Ssp_cw_raw))
oc$Ssp_cw <- to_site_period(scale_rows(Ssp_cw_raw$Ssp_cw))
## The same in the ring from 50 to 300 m (the point's own disc left out)
oc$Ssp_cw_ring <- to_site_period(scale_rows(Ssp_cw_raw$Ssp_cw_ring))
## Forest cover in the same 50-300 m ring (the landscape-ring forest term)
oc$Forest_ring <- to_site_period(scale_rows(Ssp_cw_raw$Forest_ring))
## 50 m disc shares for the continuous-land-cover model, per 10 percentage points and unscaled, so a disc of pure pasture (the reference) is 0 on every share: forest; live fence (area, fences buffered by type); dispersed-tree canopy plus intensive silvopasture at Iss_canopy_weight; other land cover with forage banks
Lc50_raw <- Row_keys %>%
  left_join(read_csv(Ssp_canopy_path, col_types = cols(Id_survey = "c", Year_grp = "c")) %>% select(Id_survey, Year_grp, Forest_50, Lf_50, Dt_cw_50, Iss_50, Other_50, Forbank_50), by = c("Id_survey", "Year_grp"), relationship = "many-to-one") %>%
  mutate(Dtiss_50 = Dt_cw_50 + Iss_canopy_weight * Iss_50, Other_50 = Other_50 + Forbank_50)
stopifnot(!anyNA(Lc50_raw))
for (v in c("Forest_50", "Lf_50", "Dtiss_50", "Other_50")) oc[[v]] <- to_site_period(Lc50_raw[[v]] / 10)
## Hinge terms with forest defined by geometry (point inside a forest polygon, negative distance to the edge) rather than by the habitat label, for models without habitat
oc[c("Dist_open_geom", "Dist_inside_geom")] <- hinge_distance(Dist_m, Dist_m < 0, Dist_scaling$SD)
## Survey period index (1-8, Time_levels order) as a location x period matrix, for period random intercepts
oc$Period <- matrix(seq_along(Time_levels), nrow = length(Site_levels), ncol = length(Time_levels), byrow = TRUE, dimnames = list(Site_levels, Time_levels))
tmsOcc_l$occ.covs <- oc

## Forest detection terms from geometry when chosen (location x period values recycled over the visits; NA where no visit was made, like the label-based Forest_bin)
to_visits <- \(m, template) ifelse(is.na(template), NA, array(as.numeric(m), dim(template)))
Fb_label <- tmsOcc_l$det.covs$Forest_bin
if (Forest_det_def == "fbin") {
  tmsOcc_l$det.covs$Forest_bin <- to_visits(Dist_m < -Forest_det_depth_m, Fb_label)
  cat("Forest_bin by geometry: visits switched forest to open", sum(Fb_label == 1 & tmsOcc_l$det.covs$Forest_bin == 0, na.rm = TRUE), "| open to forest", sum(Fb_label == 0 & tmsOcc_l$det.covs$Forest_bin == 1, na.rm = TRUE), "\n")
}
if (Forest_det_def == "fedge") {
  tmsOcc_l$det.covs$Forest_interior <- to_visits(Is_forest & Dist_m < -Forest_det_depth_m, Fb_label)
  tmsOcc_l$det.covs$Forest_edge <- to_visits(Is_forest & Dist_m >= -Forest_det_depth_m, Fb_label)
  cat("Forest detection levels (visits): open", sum(Fb_label == 0, na.rm = TRUE), "| edge", sum(tmsOcc_l$det.covs$Forest_edge == 1, na.rm = TRUE), "| interior", sum(tmsOcc_l$det.covs$Forest_interior == 1, na.rm = TRUE), "\n")
}

## Anchor species first, in the order given (y and range clipping are species-first)
stopifnot(all(Anchor_species %in% dimnames(tmsOcc_l$y)[[1]]), !anyDuplicated(Anchor_species), length(Anchor_species) >= N_factors)
Species_order <- c(Anchor_species, setdiff(dimnames(tmsOcc_l$y)[[1]], Anchor_species))
tmsOcc_l$y <- tmsOcc_l$y[Species_order, , , , drop = FALSE]
if (!is.null(tmsOcc_l$range.ind)) tmsOcc_l$range.ind <- tmsOcc_l$range.ind[Species_order, , drop = FALSE]
str(tmsOcc_l, max.level = 2)

# Loadings starting values ----
## Posterior means of the earlier fit's loadings (species x factor), computed once on the machine that holds the earlier fit (also when the script is sourced to build the data only, as the remote runner does before its queues start)
if (Lambda_start == "earlier_fit" && !file.exists(Lambda_inits_path) && isTRUE(file.exists(Lambda_source_path))) {
  Lambda_source <- readRDS(Lambda_source_path)
  saveRDS(matrix(colMeans(Lambda_source$lambda.samples), nrow = length(Lambda_source$sp.names), dimnames = list(Lambda_source$sp.names, NULL)), Lambda_inits_path)
  rm(Lambda_source); gc()
}
## Matched to species by name: the earlier fit's species keep its loadings on factors 1-2, other species and later factors start at 0; spOccupancy requires each anchor's own loading at 1 and its loadings on later factors at 0, and the earlier loadings are relative to its two anchors, so those must stay anchors 1-2 (for 3+ factors the third anchor's loadings on factors 1-2 also start at the earlier fit's values)
## Only needed when a spatial model is fitted or smoke-tested, so the non-spatial fits run where the loadings file is missing
Smoke_models <- if ("smoke" %in% run_sections) names(occ_formulas) else intersect(str_remove(str_subset(run_sections, "^smoke_"), "^smoke_"), names(occ_formulas))
Spatial_requested <- length(setdiff(union(Smoke_models, intersect(run_sections, names(occ_formulas))), Nonspatial_models)) > 0
lambda_inits <- if (Lambda_start == "earlier_fit" && Spatial_requested) {
  if (!file.exists(Lambda_inits_path)) stop("Loadings starting values not found: ", Lambda_inits_path)
  Lambda_earlier <- readRDS(Lambda_inits_path)
  Fit_species <- dimnames(tmsOcc_l$y)[[1]]
  # Species of the earlier fit no longer in the data (below the detection cutoff after a data change) are dropped
  if (!all(rownames(Lambda_earlier) %in% Fit_species)) cat("Loadings starting values: dropped", sum(!rownames(Lambda_earlier) %in% Fit_species), "species not in the data:", setdiff(rownames(Lambda_earlier), Fit_species), "\n")
  Lambda_earlier <- Lambda_earlier[rownames(Lambda_earlier) %in% Fit_species, , drop = FALSE]
  stopifnot(identical(head(Fit_species, 2), head(rownames(Lambda_earlier), 2)))
  Lambda <- matrix(0, length(Fit_species), N_factors, dimnames = list(Fit_species, NULL))
  Lambda[rownames(Lambda_earlier), seq_len(min(2, N_factors))] <- Lambda_earlier[, seq_len(min(2, N_factors))]
  Lambda[upper.tri(Lambda)] <- 0
  diag(Lambda) <- 1
  list(lambda = list(Lambda))
}

# Smoke test ----
# 10 batches on 1 chain, nothing saved: catches formula / dimension errors in about a minute per model; not for judging convergence. 'smoke' checks every model, 'smoke_<model>' one
walk(Smoke_models, \(model) {
  fit_temporal(tmsOcc_l, occ_formulas[[model]], fit_tag(model), settings = fit_settings, inits = if (!model %in% Nonspatial_models) lambda_inits, spatial = !model %in% Nonspatial_models, smoke = TRUE)
  cat("Smoke fit OK:", model, "\n")
})

## Staggered start
if (Start_delay_min > 0 && length(setdiff(run_sections, c("smoke", str_subset(run_sections, "^smoke_")))) > 0) {
  cat("Waiting", Start_delay_min, "min before fitting, from", format(Sys.time(), "%H:%M"), "\n")
  Sys.sleep(Start_delay_min * 60)
}

# Habitat-conversion models ----
walk(intersect(str_subset(names(occ_formulas), "^full1500"), run_sections), \(model) fit_temporal(tmsOcc_l, occ_formulas[[model]], fit_tag(model), settings = fit_settings, inits = lambda_inits))

# Additive models ----
## Every additive formula in occ_formulas named in run_sections, so a newly added formula needs no line of its own here
walk(intersect(str_subset(names(occ_formulas), "^full1500", negate = TRUE), run_sections), \(model) fit_temporal(tmsOcc_l, occ_formulas[[model]], fit_tag(model), settings = fit_settings, inits = if (!model %in% Nonspatial_models) lambda_inits, spatial = !model %in% Nonspatial_models))

# Forest-point groups ----
## Data subset to forest points and re-standardized before any breeding curve is swapped in (which standardizes over the subset); each group and variant is an independent call, so one failure (or a fit already on disk) does not stop the queue
if (length(Forest_run_groups)) {
  ## This script's data on the all-species set, with its variance priors (inverse-gamma(1, 0.1) on every among-species and collector-team variance); the forest covariates go on a copy of the data list
  stopifnot(Species_set == "271", Variance_prior == "ig1")
  Forest_l <- tmsOcc_l
  ## Ring canopy cover and woody canopy height at each scale-of-effect radius, scaled over the surveyed location-periods as the primary script scales its 1.5 km pair; at 1.5 km they reproduce Cover_h1500 and Height_h1500 exactly (checked 2026-12-02)
  Ring_covs <- map(setdiff(Forest_soe_radii_m, 0), \(radius) {
    rows <- ring_canopy_rows(Row_keys, read_csv(Event_covs_path, show_col_types = FALSE), read_csv(Canopy_rings_path, show_col_types = FALSE), Raster_years, radius)
    stopifnot(nrow(rows) == nrow(Row_keys), !anyNA(rows$Cover_pct))
    set_names(list(to_site_period(scale_rows(rows$Cover_pct)), to_site_period(scale_rows(rows$Height_m))), paste0(c("Cover_r", "Height_r"), radius))
  }) %>% list_flatten()
  Forest_l$occ.covs[names(Ring_covs)] <- Ring_covs
  Forest_rescale_occ <- c(Forest_rescale_occ, names(Ring_covs))
  ## Edge indicator and depth beyond the edge zone (m) at forest-labeled points, from the signed distance to the forest polygon (negative inside; polygon matched to survey year); 0 at other points, which no group here uses
  Is_forest_cell <- matrix(Forest_l$occ.covs$Habitat == Forest_level, nrow(Dist_m), ncol(Dist_m))
  Forest_l$occ.covs$Edge <- (Is_forest_cell & Dist_m > -Edge_depth_m) * 1
  Forest_l$occ.covs$Depth_beyond_edge <- ifelse(Is_forest_cell, pmax(-Dist_m - Edge_depth_m, 0), 0)
  Forest_sites <- which(Forest_l$occ.covs$Habitat == Forest_level)
  ## Members of each group, ordered by forest-point detections (anchors are moved to the front later)
  Forest_detections <- apply(Forest_l$y[, Forest_sites, , , drop = FALSE], 1, sum, na.rm = TRUE)
  Members <- list(
    Forest_all = names(Forest_detections)[Forest_detections >= Forest_all_min_detections],
    Understory_insect = read_csv(Membership_path, show_col_types = FALSE) %>% filter(Understory_insectivore) %>% pull(Species_ayerbe) %>% str_replace_all(" ", "_")
  ) %>% map(\(species) species[order(-Forest_detections[species])])
  stopifnot(unlist(Members) %in% names(Forest_detections))
  ## Settings shared by every forest fit: the primary model's, with the forest detection formula, the wider range prior and this script's output folder (priors replaced whole, since modifyList() would merge the nested phi.unif bounds by position)
  Forest_settings <- modifyList(fit_settings, list(out_dir = Forest_out_dir, det.formula = Forest_det_formula))
  Forest_settings$priors$phi.unif <- list(3 / (Phi_range_km[2] * 1e3), 3 / (Phi_range_km[1] * 1e3))
  Guild_curves <- read_csv(Guild_breeding_path, show_col_types = FALSE)
  Julian_scaling <- read_csv(Scaling_path, show_col_types = FALSE) %>% filter(Process == "detection", Covariate == "Julian_day")
  stopifnot(nrow(Julian_scaling) == 1)
  Site_ids <- site_location_ids(msOcc_l$occ.covs, read_csv(Event_covs_path, show_col_types = FALSE))

  walk(Forest_run_groups, \(group) {
    n_factors <- Group_factors[[group]]
    anchors <- Anchors[[group]]
    stopifnot(length(anchors) == n_factors, anchors %in% Members[[group]])
    species <- c(anchors, setdiff(Members[[group]], anchors))
    inits <- if (group %in% names(Loadings_start)) list(lambda = list(reanchor_loadings(readRDS(Loadings_start[[group]]), species, anchors)))
    guild_breeding <- group %in% names(Breeding_guild)
    cat("\n", group, ":", length(species), "species,", n_factors, "factor(s), anchors", paste(anchors, collapse = ", "), "| breeding curve", if (guild_breeding) Breeding_guild[[group]] else "community-wide", "\n")
    data <- subset_species(Forest_l, species) %>% subset_sites(Forest_sites)
    surveyed_det <- apply(!is.na(data$y), 2:4, any)
    data$occ.covs <- rescale_covs(data$occ.covs, Forest_rescale_occ, apply(surveyed_det, 1:2, any))
    data$det.covs <- rescale_covs(data$det.covs, c(Forest_rescale_det, if (!guild_breeding) "Prob_breed"), surveyed_det)
    if (guild_breeding) data <- swap_breeding(data, filter(Guild_curves, Guild == Breeding_guild[[group]]), Julian_scaling$Mean, Julian_scaling$SD, Site_ids)
    iwalk(forest_variant_formulas(Forest_formula_group[[group]] %||% Forest_formula, Forest_soe_radii_m, swap_landscape_terms("Cover_h1500 * Height_h1500")), \(formula, variant) {
      ## Fit name: group, factor count, _ring for the ring silvopasture cover, _lr for the landscape rings, _pr for the inverse-gamma(1, 0.1) variance priors, _gbreed for a guild breeding curve, _phi<upper km>, _ch50 for the 50 m canopy height, _lstart for the loadings start, then the variant and _short
      tag <- paste0(group, "_forest_f", n_factors, if ("Ssp_cw_ring" %in% all.vars(formula)) "_ring", if ("Forest_ring" %in% all.vars(formula)) "_lr", "_pr", if (guild_breeding) "_gbreed", "_phi", Phi_range_km[2], if ("Canopy_height_m" %in% all.vars(formula)) "_ch50", if (group %in% names(Loadings_start)) "_lstart", variant, if (Forest_short) "_short")
      tryCatch(
        fit_temporal(data, formula, tag, settings = Forest_settings, mcmc = if (Forest_short) mcmc_short else Forest_settings$mcmc, n_factors = n_factors, inits = inits, smoke = group %in% Forest_smoke_groups),
        error = \(e) message("Fit failed for ", group, variant, ": ", conditionMessage(e))
      )
      invisible(gc())
    })
  })
}
