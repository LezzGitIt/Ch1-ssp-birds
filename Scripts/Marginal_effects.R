## PhD birds in silvopastoral landscapes ##
# Marginal-effects plots (predicted occupancy or detection along a covariate, optionally by a categorical covariate such as Habitat) for a fitted spOccupancy multi-species model.
# The plotted curve is the mean across species of each species' predicted probability, computed within each posterior draw (so the band is posterior uncertainty), with random effects (e.g. farm unit) and the spatial effect at 0; every non-focal covariate is held at its mean (numeric) or reference level (categorical).
# Same approach as Doser's stPGOcc-effects-plot-example.R (local copy in Extra_scripts/): a grid over the observed range, other covariates at 0 on the scaled axis, and a hand-built X.0 with the model's column names. Differences: multi-species (averaged across species per draw), the probabilities are computed directly from the species coefficients (the same fixed-effects prediction as predict() with ignore.RE = TRUE, but it also works for multi-season fits, whose X is a site x period x coefficient array), and the axis is back-transformed with the scaling saved by 01_Wrangling_ms.R.
# Works for single-season (stacked) and multi-season fits; for a multi-season fit, point the data list at the stacked list it was built from (same covariates, one row per surveyed location-period), which supplies the observed ranges and the scaling.

# Libraries ---------------------------------------------------------------
library(tidyverse)
library(spOccupancy)
ggplot2::theme_set(cowplot::theme_cowplot())
source("Scripts/spOcc_fns.R")

# Configuration -----------------------------------------------------------
## Which fits to plot, one data list per run, because the observed ranges and the scaling come from the stacked list the fits were built from: "lc2711" = the fits on the land cover as corrected on 2026-11-27 (Lc2711_specs below); "hab_fix" = the 98-species fits on the earlier land cover (plot_specs below, plus the distance and multi-panel figures)
Run_set <- "lc2711"
## Species set of the "lc2711" fits: "97" (species detected on at least 19 visits) or "271" (all species, range-clipped); its inputs and fit names come from current_fits (spOcc_fns.R)
Species_set <- "271"
# Stacked list the multi-season fits were built from (spOccupancy_temporal.R)
msOcc_l_path <- c(lc2711 = paste0("Derived/Rdata/Model_input/Stacked/msOcc_l_meta_", Species_set, "_", current_fits[[Species_set]]$data_tag, ".rds"), hab_fix = "Derived/Rdata/Model_input/Stacked/msOcc_l_meta_98_hab_fix_jit1cm.rds")[[Run_set]]
# Landscape-metrics table (forest cover within 300 m; survey ID to location code) and the wrangling repo's site table (silvopasture type per location), for Forest_300 and Habitat_split
Lsm_path <- "../Farm_diversity/Derived/Excels/Event_covs_lsm.csv"
Site_covs_path <- "../Ssp-bird-data-wrangling/Derived/Excels/Site_covs.csv"

## One figure per row: the fitted model, a short tag for the file name, and the focal variables. Either focal variable can be NA: no focal_cat gives one curve along focal_cont; no focal_cont gives a point + interval per level. Whether the two interact is decided by the loaded model's formula, not here. Every row must be fitted to the data list above
# focal_cat can be Habitat or Habitat_split (silvopasture split into live fence and dispersed trees) for fits with that term
# The hinge-coded model set (spOccupancy_temporal.R): one habitat interaction per model, precipitation from the primary model (Multi_spp_100 row 107), time (row 109), silvopasture cover within 300 m (row 111), and the primary model with silvopasture split by type (row 126); the distance interaction (row 108) is drawn in its own section below
plot_specs <- tribble(
  ~model_tag,                ~Occ_mod_path,                                                                          ~focal_cont, ~focal_cat,
  "temporal_prec_hinge_f2",  "Derived/Rdata/Model_output/Temporal/Occ_mod_98spp_prec_hinge_f2_inits_2026-11-08.rds",  "Tot_prec",  "Habitat",
  "temporal_year_hinge_f2",  "Derived/Rdata/Model_output/Temporal/Occ_mod_98spp_year_hinge_f2_inits_2026-11-08.rds",  "Year1",     "Habitat",
  "temporal_hab_ssp_f2",     "Derived/Rdata/Model_output/Temporal/Occ_mod_98spp_hab_ssp_f2_inits_2026-11-09.rds",     "ssp",       "Habitat",
  "temporal_split_hinge_f2", "Derived/Rdata/Model_output/Temporal/Occ_mod_98spp_split_hinge_f2_inits_2026-11-15.rds", NA,          "Habitat_split",
  # Habitat by landscape canopy cover within 1.5 km, with (primary) and without the cover-by-height adjustment (scale-of-effect analysis, 2026-11-21); habitat and rainfall additive, woody canopy height at its mean
  "soe_ctx1500",             "Derived/Rdata/Model_output/Temporal/Scale_of_effect/Occ_mod_98spp_soe_ctx1500_2026-11-21.rds", "Cover_h1500", "Habitat",
  "soe_ctx1500_noht",        "Derived/Rdata/Model_output/Temporal/Scale_of_effect/Occ_mod_98spp_soe_ctx1500_noht_2026-11-21.rds", "Cover_h1500", "Habitat",
  # Combined habitat-conversion model at 1.5 km (habitat by landscape canopy cover, by silvopasture cover within 300 m and by rainfall in one fit, with the cover-by-height adjustment; 2026-11-22), one figure per interaction
  "soe_full1500",            "Derived/Rdata/Model_output/Temporal/Scale_of_effect/Occ_mod_98spp_soe_full1500_2026-11-21.rds", "Cover_h1500", "Habitat",
  "soe_full1500",            "Derived/Rdata/Model_output/Temporal/Scale_of_effect/Occ_mod_98spp_soe_full1500_2026-11-21.rds", "ssp",         "Habitat",
  "soe_full1500",            "Derived/Rdata/Model_output/Temporal/Scale_of_effect/Occ_mod_98spp_soe_full1500_2026-11-21.rds", "Tot_prec",    "Habitat",
  # Habitat-conversion model with forest cover within 300 m and canopy-weighted silvopasture within 300 m (2026-11-23), the model the conversion scenarios use: habitat contrasts and one figure per interaction
  "soe_full1500_f300_cw",    "Derived/Rdata/Model_output/Temporal/Scale_of_effect/Occ_mod_98spp_soe_full1500_f300_cw_2026-11-23.rds", NA,            "Habitat",
  "soe_full1500_f300_cw",    "Derived/Rdata/Model_output/Temporal/Scale_of_effect/Occ_mod_98spp_soe_full1500_f300_cw_2026-11-23.rds", "Cover_h1500", "Habitat",
  "soe_full1500_f300_cw",    "Derived/Rdata/Model_output/Temporal/Scale_of_effect/Occ_mod_98spp_soe_full1500_f300_cw_2026-11-23.rds", "Ssp_cw",      "Habitat",
  "soe_full1500_f300_cw",    "Derived/Rdata/Model_output/Temporal/Scale_of_effect/Occ_mod_98spp_soe_full1500_f300_cw_2026-11-23.rds", "Tot_prec",    "Habitat",
  # Habitat contrasts of the same model with area-based silvopasture and the riparian-forest indicator (2026-11-22); forest is non-riparian forest (fixed_vals)
  "soe_full1500_f300_rip",   "Derived/Rdata/Model_output/Temporal/Scale_of_effect/Occ_mod_98spp_soe_full1500_f300_rip_2026-11-22.rds", NA, "Habitat"
)
## Fits on the corrected land cover: the DAG base model (Multi_spp_100 row 145) for the habitat contrasts and the silvopasture canopy within 300 m (additive: one curve, averaged over habitats), the habitat-conversion model with silvopasture split by type (row 144) for the habitat contrasts and one figure per interaction, and the base model plus habitat by time (row 146) for the time trend
## Fit names (spOccupancy_temporal.R's fit tags) and which of them to plot, e.g. only the conversion model when the others are not fitted for this species set; each is found by species set and name, whatever its date
Lc2711_fit_tags <- c(base = "add_split_f2_inits", conversion = "full1500_f300_cw_split_f2_inits", time = "add_split_year_f2_inits", rip = "add_split_rip_f2_inits", time_farm = "add_split_year_farm_f2_inits") %>% paste0(current_fits[[Species_set]]$fit_suffix) %>% set_names(c("base", "conversion", "time", "rip", "time_farm"))
# The report's time model on all species (Meta_gradient row 96, 2026-12-19): forest reference, landscape rings, habitat by within-farm survey date, one between-farm term and a period random intercept; its name does not follow the suffix pattern above
if (Species_set == "271") Lc2711_fit_tags[["time_farm"]] <- "add_split_year_farm_wthin_prd_f2_inits_ring_lr_pr_fref"
Lc2711_models <- c("time", "rip", "time_farm")
Lc2711_paths <- if (Run_set == "lc2711") map_chr(Lc2711_fit_tags[Lc2711_models], \(tag) find_fit(Species_set, tag, slim_ok = TRUE)) else character(0)
# Figure tags carry the species count, so the two species sets' figures sit side by side
Lc2711_tags <- c(base = "add_split", conversion = "full1500_f300_cw_split", time = "add_split_year", rip = "add_split_rip", time_farm = if (Species_set == "271") "add_split_year_farm_wthin_prd" else "add_split_year_farm") %>% map_chr(\(tag) paste0(tag, "_", Species_set))
Lc2711_specs <- tribble(
  ~fit,          ~focal_cont,   ~focal_cat,
  "base",        NA,            "Habitat_split",
  "base",        current_fits[[Species_set]]$ssp_cov, NA,
  "time",        "Year_cont",   "Habitat_split",
  # Habitat contrasts at the mean survey date, for the 271-species set, where no base fit exists (preliminary report, 2026-12-15)
  "time",        NA,            "Habitat_split",
  # Surrounding silvopasture averaged over habitats (additive term), beside the habitat-conversion model's per-habitat curves in the preliminary report (2026-12-16)
  "time",        current_fits[[Species_set]]$ssp_cov, NA,
  # Habitat contrasts with forest split into non-riparian and riparian forest (additive base model, 2026-12-16)
  "rip",         NA,            "Habitat_split_rip",
  # Within-farm trend by habitat from the habitat-by-time model with survey date split between and within farms, the preliminary report's time figure (2026-12-16); the between-farm part is held at its mean
  "time_farm",   "Year_wthin_farm", "Habitat_split",
  # The same trend averaged over the habitats (weighted by their shares of location-periods), panel a of the report's time figure (2026-12-16)
  "time_farm",   "Year_wthin_farm", NA,
  "conversion",  NA,           "Habitat_split",
  "conversion",  "Cover_h1500", "Habitat_split",
  "conversion",  current_fits[[Species_set]]$ssp_cov, "Habitat_split",
  "conversion",  "Tot_prec",    "Habitat_split"
) %>%
  filter(fit %in% Lc2711_models) %>%
  mutate(model_tag = Lc2711_tags[fit], Occ_mod_path = Lc2711_paths[fit], .before = 1) %>%
  select(model_tag, Occ_mod_path, focal_cont, focal_cat)
if (Run_set == "lc2711") plot_specs <- Lc2711_specs
# Canopy-weighted silvopasture within 300 m per survey (written by the silvopasture-canopy script), for the canopy-weighted fits
Ssp_canopy_path <- "Derived/Excels/Model_inputs/Ssp_canopy_by_survey.csv"
# Figures go to a subfolder of Fig_root by model family (the land-cover-corrected fits one level further down, by species set): the habitat-conversion model the scenarios use, the earlier scale-of-effect fits, and (any tag not listed) the hinge-coded model set with its multi-panel figures
Fig_root <- "Figures/Marginal_effects"
Fig_subdirs <- c(soe_full1500_f300_cw = "Habitat_conversion", set_names(file.path(c("Habitat_conversion", "Base_model", "Base_model", "Base_model", "Base_model"), paste0(Species_set, "spp")), Lc2711_tags[c("conversion", "base", "time", "rip", "time_farm")]), soe_ctx1500 = "Scale_of_effect", soe_ctx1500_noht = "Scale_of_effect", soe_full1500 = "Scale_of_effect", soe_full1500_f300_rip = "Scale_of_effect")
Hinge_dir <- file.path(Fig_root, "Hinge_models")
walk(file.path(Fig_root, unique(c(Fig_subdirs, "Hinge_models"))), \(d) dir.create(d, showWarnings = FALSE, recursive = TRUE))
# Ring cover, woody canopy height and mean survey date per surveyed row (written by the scale-of-effect script), for the scale-of-effect fits, and the radius their terms use
Fit_covs_path <- "Derived/Excels/Model_inputs/Scale_of_effect_fit_covs.csv"
Fit_covs_radius_m <- 1500
# Distance interaction model (hinge-coded, with a silvopasture-specific slope outside forest)
Dist_mod_path <- "Derived/Rdata/Model_output/Temporal/Occ_mod_98spp_dist_hinge_f2_inits_2026-11-08.rds"
Dist_model_tag <- "temporal_dist_hinge_f2_inits"

response <- "occupancy" # "occupancy" or "detection"
# Draw each categorical level in its own panel (with that level's species curves) rather than overlaid in one panel
facet_by_cat <- FALSE
# Faint per-species curves (or points); they can only be matched to a community estimate when there is one per panel, so by default (NULL) they are drawn only then
show_species <- NULL
# Predict focal_cont only across the values observed for each plotted level, and for the levels at which non-focal categorical covariates are held (e.g. no pasture points lie inside forest), rather than across the full range
restrict_to_observed <- TRUE
# Covariates plotted alone (no focal_cat) as one curve averaged over the habitats (weighted by their shares of location-periods) rather than at the reference habitat: additive terms, which share one logit-scale slope across habitats but whose probability-scale curve depends on the habitat's level
marginalize_conts <- c("Ssp_cw", "Ssp_cw_ring", "Year_wthin_farm")
marginalize_over <- "Habitat_split"
## Averaged curves drawn only over the range every habitat spans (the within-farm date: only forest points reach more than 3 years before their farm's mean date), so no habitat's trend is extrapolated into the average
shared_range_conts <- "Year_wthin_farm"
# In-figure caption giving the model tag and plotting conventions; FALSE for figures captioned elsewhere, e.g. in a report
show_caption <- FALSE
# Larger axis and legend text (points) for the figures the preliminary report joins side by side as its time figure
large_text_models <- "time_farm"
large_text_size <- 16

pred_n <- 200
ci_level <- 0.95
# Optional override of the default value of any non-focal covariate, on the model's (scaled) scale, e.g. list(Year1 = 0, Habitat = "Ssp")
# Forest cover within 300 m at its mean; the riparian indicator at 0 (non-riparian forest), as pasture and silvopasture points are never riparian
fixed_vals <- list(Forest_300 = 0, Riparian = 0)
### Hinge-coded fits: distance terms at a reference supported by each habitat's data, set per habitat in the prediction grid (overrides fixed_vals for these two terms)
# Pasture and silvopasture share one distance outside forest, because their siting difference (silvopasture points sit closer to forest) is confounding, not part of the habitat effect; 100 m lies inside both habitats' interquartile ranges. No pasture point lies closer than ~33 m to forest, so the edge (0 m) is outside the pasture data.
Ref_open_m <- 100
# Forest sits at its median depth inside forest over the surveyed forest location-year-groups (computed in Load data), as depth is a consequence of being forest and has no counterpart in the open habitats
hinge_ref_m <- c(Dist_open = Ref_open_m, Dist_inside = NA)

# Display names and colours (same palette as the NMDS figure)
level_labels <- c(Pastizales = "Pasture", Ssp = "Silvopasture", Live_fence = "Live fence", Dispersed_trees = "Dispersed trees", Bosque = "Forest", Riparian = "Forest (riparian)", N = "Not in forest", Y = "In forest")
# The two silvopasture types as a light (live fence) and a dark (dispersed trees) shade of the silvopasture purple
# Riparian forest in sky blue (Okabe-Ito), apart from the forest green and the silvopasture purples
level_colors <- c(Pasture = "#eda100", Silvopasture = "#6250d6", `Live fence` = "#a294f0", `Dispersed trees` = "#3d2a9e", Forest = "#008300", `Forest (riparian)` = "#56B4E9")
axis_labels <- c(
  Dist_forest = "Distance to forest edge (m; negative = inside forest)", Tot_prec = "Annual precipitation (mm)",
  Year1 = "Year", Survey_date = "Year", Year_cont = "Year", Year_wthin_farm = "Years from the farm's mean survey date", Forest_ring = "Forest cover 50-300 m from the point (%)", Cover_300_1500 = "Canopy cover 300 m-1.5 km from the point (%)", Height_300_1500 = "Woody canopy height 300 m-1.5 km from the point (m)", ssp = "Silvopasture within 300 m (%)", Ssp_cw = "Silvopasture canopy within 300 m (%)", Ssp_cw_ring = "Silvopasture canopy 50-300 m from the point (%)", Canopy_cover = "Forest cover within 1 km (%)", Cover_h1500 = "Canopy cover within 1.5 km (%)",
  Habitat = "Habitat", Pc_start = "Start time (hours after midnight)", Prob_breed = "Breeding probability"
)
# Applied after back-transforming: offsets are added (Year1, in fits built before 2026-11-09, is stored as the two-digit first year of the year group; Survey_date is already in decimal years), divisors convert units (Pc_start is in seconds)
axis_offsets <- c(Year1 = 2000)
axis_divisors <- c(Pc_start = 3600)
# Axes labelled in whole years every 2 (time would otherwise get ticks such as 2012.5)
integer_axes <- c("Year1", "Survey_date", "Year_cont", "Year_wthin_farm")

# Load data ---------------------------------------------------------------
msOcc_l <- readRDS(msOcc_l_path)
scaling <- read_csv(str_replace(msOcc_l_path, "\\.rds$", "_scaling.csv"), show_col_types = FALSE)
# Covariates of the plotted process, one vector per covariate (detection covariates are site x replicate matrices, flattened column-wise so all covariates stay aligned)
covs <- list(occupancy = msOcc_l$occ.covs, detection = msOcc_l$det.covs)[[response]]
if (is.null(covs)) stop("response must be 'occupancy' or 'detection'.")
covs <- map(covs, \(x) if (is.data.frame(x) || is.matrix(x)) unlist(as.data.frame(x), use.names = FALSE) else x)
# Occupancy terms the data list does not store, built as in spOccupancy_temporal.R: hinge-coded distance to the forest edge (Dist_open outside forest, Dist_inside inside it), forest cover within 300 m and Habitat_split
if (response == "occupancy") {
  Dist_scaling <- filter(scaling, Process == "occupancy", Covariate == "Dist_forest")
  covs[c("Dist_open", "Dist_inside")] <- hinge_distance(covs$Dist_forest * Dist_scaling$SD + Dist_scaling$Mean, covs$Habitat == "Bosque", Dist_scaling$SD)
  # Forest's reference depth: median depth inside forest (m) over the surveyed forest location-year-groups
  hinge_ref_m[["Dist_inside"]] <- forest_reference_depth(covs$Dist_forest * Dist_scaling$SD + Dist_scaling$Mean, covs$Habitat == "Bosque", covs$Id_survey, covs$Year_grp)
  cat("Hinge reference: open habitats", hinge_ref_m[["Dist_open"]], "m outside forest, forest", round(hinge_ref_m[["Dist_inside"]], 1), "m inside\n")
  covs$Habitat_split <- split_ssp(covs$Habitat, covs$Id_survey, Lsm_path, Site_covs_path)
  # Forest cover within 300 m, scaled over the surveyed location-periods as in the fits
  Forest_raw <- tibble(Id_survey = as.character(covs$Id_survey), Year_grp = covs$Year_grp) %>%
    left_join(distinct(read_csv(Lsm_path, show_col_types = FALSE), Id_survey, Year_grp, forest), by = c("Id_survey", "Year_grp"), relationship = "many-to-one") %>%
    pull(forest)
  stopifnot(!anyNA(Forest_raw))
  covs$Forest_300 <- (Forest_raw - mean(Forest_raw)) / sd(Forest_raw)
  # Riparian forest indicator (1 at riparian forest points, 0 elsewhere), as in the habitat-conversion fits
  covs$Riparian <- riparian_forest(covs$Habitat, covs$Id_survey, Lsm_path, Site_covs_path)
  # Habitat with silvopasture split by type and riparian forest as its own level, as in spOccupancy_temporal.R
  covs$Habitat_split_rip <- factor(if_else(covs$Riparian == 1, "Riparian", as.character(covs$Habitat_split)), levels = c(levels(covs$Habitat_split), "Riparian"))
  # Canopy-weighted silvopasture within 300 m (Ssp_cw) and in the ring from 50 to 300 m (Ssp_cw_ring), scaled over the surveyed location-periods as in the fits, with their means and SDs added to the scaling table
  Ssp_cw_raw <- tibble(Id_survey = as.character(covs$Id_survey), Year_grp = as.character(covs$Year_grp)) %>%
    left_join(read_csv(Ssp_canopy_path, col_types = cols(Id_survey = "c", Year_grp = "c")) %>% select(Id_survey, Year_grp, Ssp_cw, Ssp_cw_ring, Forest_ring), by = c("Id_survey", "Year_grp"), relationship = "many-to-one") %>%
    select(Ssp_cw, Ssp_cw_ring, Forest_ring)
  stopifnot(!anyNA(Ssp_cw_raw))
  covs[names(Ssp_cw_raw)] <- map(Ssp_cw_raw, \(x) (x - mean(x)) / sd(x))
  scaling <- bind_rows(scaling, tibble(Process = "occupancy", Covariate = names(Ssp_cw_raw), Mean = map_dbl(Ssp_cw_raw, mean), SD = map_dbl(Ssp_cw_raw, sd)))
  # Scale-of-effect terms (ring cover and woody canopy height at Fit_covs_radius_m, mean survey date), scaled over the surveyed location-periods as in those fits, with their means and SDs added to the scaling table so the axis is back-transformed
  Fit_raw <- tibble(Id_survey = as.character(covs$Id_survey), Year_grp = as.character(covs$Year_grp), Season = as.character(covs$Season)) %>%
    left_join(read_csv(Fit_covs_path, col_types = cols(Id_survey = "c", Year_grp = "c", Season = "c")) %>% filter(Radius_m == Fit_covs_radius_m), by = c("Id_survey", "Year_grp", "Season"), relationship = "one-to-one") %>%
    select(Cover_pct, Height_m, Survey_date, Cover_pct_in300, Height_m_in300) %>%
    set_names(c(paste0(c("Cover_h", "Height_h"), Fit_covs_radius_m), "Survey_date", paste0(c("Cover_300_", "Height_300_"), Fit_covs_radius_m)))
  stopifnot(!anyNA(Fit_raw))
  # Mean survey date is Survey_date in the earlier scale-of-effect fits and Year_cont (the long-term time trend) in later ones
  Fit_raw$Year_cont <- Fit_raw$Survey_date
  covs[names(Fit_raw)] <- map(Fit_raw, \(x) (x - mean(x)) / sd(x))
  scaling <- bind_rows(scaling, tibble(Process = "occupancy", Covariate = names(Fit_raw), Mean = map_dbl(Fit_raw, mean), SD = map_dbl(Fit_raw, sd)))
  # Mean survey date split into a between-farm part (each farm's mean over its surveyed location-periods) and a within-farm part (the deviation from it), on Year_cont's scale as in spOccupancy_temporal.R; the within-farm part back-transforms to years from the farm's mean date
  covs$Year_btwn_farm <- ave(covs$Year_cont, covs$Farm_num)
  covs$Year_wthin_farm <- covs$Year_cont - covs$Year_btwn_farm
  scaling <- bind_rows(scaling, tibble(Process = "occupancy", Covariate = c("Year_btwn_farm", "Year_wthin_farm"), Mean = c(mean(Fit_raw$Survey_date), 0), SD = sd(Fit_raw$Survey_date)))
}

# Plot --------------------------------------------------------------------
plot_settings <- list(
  pred_n = pred_n, ci_level = ci_level, restrict_to_observed = restrict_to_observed, fixed_vals = fixed_vals, hinge_ref_m = hinge_ref_m,
  facet_by_cat = facet_by_cat, show_species = show_species, show_caption = show_caption, level_labels = level_labels, level_colors = level_colors,
  axis_labels = axis_labels, axis_offsets = axis_offsets, axis_divisors = axis_divisors, integer_axes = integer_axes
)
# NA in plot_specs means no focal variable of that kind
marginal_plots <- pmap(plot_specs, \(model_tag, Occ_mod_path, focal_cont, focal_cat) {
  settings <- if (is.na(focal_cat) && focal_cont %in% marginalize_conts) modifyList(plot_settings, list(marginalize_cat = marginalize_over, marginalize_shared_range = focal_cont %in% shared_range_conts)) else plot_settings
  if (model_tag %in% Lc2711_tags[large_text_models]) settings$text_size <- large_text_size
  make_marginal_plot(Occ_mod_path, model_tag, if (is.na(focal_cont)) NULL else focal_cont, if (is.na(focal_cat)) NULL else focal_cat, covs, scaling, response, settings, file.path(Fig_root, Fig_subdirs[model_tag] %|% "Hinge_models"))
}) |> set_names(plot_specs$model_tag)

# Distance to the forest edge ----
### Earlier land cover only: the distance-interaction model and the hinge-model panels were fitted on the 98-species list
if (Run_set == "hab_fix") {
  ### The distance interaction model's terms (Dist_open, Ssp_Dist_open, Dist_inside) do not map onto one covariate axis, so it is drawn here on one signed axis in metres (negative = inside forest): forest's curve comes from Dist_inside, pasture's and silvopasture's from Dist_open (+ Ssp_Dist_open), meeting at the edge; same conventions as make_marginal_plot() otherwise, non-distance covariates at their mean
  Dist_mod <- readRDS(Dist_mod_path)
  # Observed signed distance (m) per habitat, clipped at the edge as in the hinge terms
  Dist_obs <- tibble(Habitat = as.character(covs$Habitat), Dist_m = covs$Dist_forest * Dist_scaling$SD + Dist_scaling$Mean) %>%
    mutate(Dist_m = if_else(Habitat == "Bosque", pmin(Dist_m, 0), pmax(Dist_m, 0)))
  dist_pred_df <- Dist_obs %>%
    summarise(lo = min(Dist_m), hi = max(Dist_m), .by = Habitat) %>%
    reframe(Dist_m = seq(lo, hi, length.out = pred_n), .by = Habitat) %>%
    mutate(Dist_open = if_else(Habitat == "Bosque", 0, Dist_m / Dist_scaling$SD), Dist_inside = if_else(Habitat == "Bosque", -Dist_m / Dist_scaling$SD, 0))
  dist_cols <- dimnames(Dist_mod$X)[[3]]
  X_dist <- with(dist_pred_df, cbind(
    "(Intercept)" = 1, HabitatSsp = Habitat == "Ssp", HabitatBosque = Habitat == "Bosque",
    Dist_open = Dist_open, Ssp_Dist_open = Dist_open * (Habitat == "Ssp"), Dist_inside = Dist_inside,
    Tot_prec = mean(covs$Tot_prec), ssp = mean(covs$ssp), Year1 = mean(covs$Year1)
  ))
  stopifnot(setequal(colnames(X_dist), dist_cols))
  X_dist <- X_dist[, dist_cols]
  # Draws x grid rows x species, then the mean across species within each draw
  dist_samples <- vapply(Dist_mod$sp.names, \(sp) plogis(as.matrix(Dist_mod$beta.samples[, paste(dist_cols, sp, sep = "-")]) %*% t(X_dist)), matrix(0, nrow(Dist_mod$beta.samples), nrow(X_dist)))
  dist_quants <- apply(apply(dist_samples, c(1, 2), mean), 2, quantile, probs = c((1 - ci_level) / 2, 0.5, 1 - (1 - ci_level) / 2))
  dist_mean_df <- dist_pred_df %>%
    mutate(low = dist_quants[1, ], mean = dist_quants[2, ], high = dist_quants[3, ], Habitat = factor(level_labels[Habitat], levels = c("Pasture", "Silvopasture", "Forest")))
  dist_caption <- sprintf("%s. Bold: mean across %d species, %g%% CrI, with no spatial effect; other covariates at their mean. Forest: depth inside forest (Dist_inside); pasture and silvopasture: distance from the forest edge (Dist_open, with a silvopasture-specific slope).", Dist_model_tag, length(Dist_mod$sp.names), 100 * ci_level)
  rm(Dist_mod, dist_samples); gc()
  marginal_dist <- ggplot(dist_mean_df, aes(x = Dist_m)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_ribbon(aes(ymin = low, ymax = high, fill = Habitat), alpha = 0.25) +
    geom_line(aes(y = mean, color = Habitat), linewidth = 1.2) +
    scale_color_manual(values = level_colors, aesthetics = c("color", "fill")) +
    annotate("text", x = c(-5, 5), y = Inf, label = c("inside forest", "outside forest"), hjust = c(1, 0), vjust = 1.5, size = 3.5, color = "grey40") +
    labs(x = axis_labels["Dist_forest"], y = "Mean occupancy across species", color = NULL, fill = NULL, caption = if (show_caption) str_wrap(dist_caption, 110) else NULL) +
    theme_bw() +
    theme(plot.caption = element_text(hjust = 0))
  ggsave(paste0(Hinge_dir, "/marginal_", Dist_model_tag, "_habitat_dist_forest.png"), marginal_dist, width = 8, height = 5.5, bg = "white")
  print(marginal_dist)

}

# Interaction figures ----
if (Run_set == "hab_fix") {
  ### Multi-panel figures, one per question: context (precipitation and distance to the forest edge, side by side), time, and silvopasture cover within 300 m; short axis titles and the legend above the panels
  interaction_panels <- list(prec = marginal_plots$temporal_prec_hinge_f2 + labs(x = "Annual precipitation (mm)"), dist = marginal_dist + labs(x = "Distance to forest edge (m)", caption = NULL), time = marginal_plots$temporal_year_hinge_f2 + labs(x = "Year"), ssp_cover = marginal_plots$temporal_hab_ssp_f2 + labs(x = "Silvopasture within 300 m (%)")) %>%
    map(\(p) p + theme(axis.title = element_text(size = 11), legend.position = "top"))
  ## Context: precipitation and distance, with the y title on the left panel only and one shared legend
  shared_legend <- cowplot::get_plot_component(interaction_panels$prec, "guide-box-top")
  context_panels <- map(interaction_panels[c("prec", "dist")], \(p) p + theme(legend.position = "none"))
  context_panels$dist <- context_panels$dist + labs(y = NULL)
  context_grid <- patchwork::wrap_plots(map(context_panels, \(p) p + theme(plot.tag.location = "margin")), ncol = 2) + patchwork::plot_annotation(tag_levels = "a")
  context_fig <- cowplot::plot_grid(shared_legend, context_grid, ncol = 1, rel_heights = c(0.08, 1))
  ggsave(file.path(Hinge_dir, "marginal_context_panel.png"), context_fig, width = 9, height = 4.2, bg = "white")
  print(context_fig)
  ## Time and silvopasture cover within 300 m, one panel each
  ggsave(file.path(Hinge_dir, "marginal_time_panel.png"), interaction_panels$time, width = 5.5, height = 4.5, bg = "white")
  print(interaction_panels$time)
  ggsave(file.path(Hinge_dir, "marginal_ssp_cover_panel.png"), interaction_panels$ssp_cover, width = 5.5, height = 4.5, bg = "white")
  print(interaction_panels$ssp_cover)
}

# Corrected land cover: distance to the forest edge and the context figure ----
### The habitat-conversion model's distance terms on one signed axis in metres (negative = inside forest): pasture, live fence and dispersed trees share the slope outside forest (Dist_open) and differ only in their habitat step, forest has its own slope inside (Dist_inside); every other covariate at its mean (0 on the scaled axis), so the habitat interactions drop out
if (Run_set == "lc2711" && "conversion" %in% Lc2711_models) {
  Conv_mod <- readRDS(Lc2711_paths[["conversion"]])
  conv_cols <- dimnames(Conv_mod$X)[[3]]
  Dist_obs_split <- tibble(Habitat = as.character(covs$Habitat_split), Dist_m = covs$Dist_forest * Dist_scaling$SD + Dist_scaling$Mean) %>%
    mutate(Dist_m = if_else(Habitat == "Bosque", pmin(Dist_m, 0), pmax(Dist_m, 0)))
  conv_pred_df <- Dist_obs_split %>%
    summarise(lo = min(Dist_m), hi = max(Dist_m), .by = Habitat) %>%
    reframe(Dist_m = seq(lo, hi, length.out = pred_n), .by = Habitat)
  X_conv <- matrix(0, nrow(conv_pred_df), length(conv_cols), dimnames = list(NULL, conv_cols))
  X_conv[, "(Intercept)"] <- 1
  for (lvl in setdiff(unique(conv_pred_df$Habitat), "Pastizales")) X_conv[conv_pred_df$Habitat == lvl, paste0("Habitat_split", lvl)] <- 1
  X_conv[, "Dist_open"] <- if_else(conv_pred_df$Habitat == "Bosque", 0, conv_pred_df$Dist_m / Dist_scaling$SD)
  X_conv[, "Dist_inside"] <- if_else(conv_pred_df$Habitat == "Bosque", -conv_pred_df$Dist_m / Dist_scaling$SD, 0)
  # Draws x grid rows x species, then the mean across species within each draw
  conv_samples <- vapply(Conv_mod$sp.names, \(sp) plogis(as.matrix(Conv_mod$beta.samples[, paste(conv_cols, sp, sep = "-")]) %*% t(X_conv)), matrix(0, nrow(Conv_mod$beta.samples), nrow(X_conv)))
  conv_quants <- apply(apply(conv_samples, c(1, 2), mean), 2, quantile, probs = c((1 - ci_level) / 2, 0.5, 1 - (1 - ci_level) / 2))
  rm(Conv_mod, conv_samples); gc()
  conv_dist_df <- conv_pred_df %>%
    mutate(low = conv_quants[1, ], mean = conv_quants[2, ], high = conv_quants[3, ], Habitat = factor(level_labels[Habitat], levels = c("Pasture", "Live fence", "Dispersed trees", "Forest")))
  marginal_dist_conv <- ggplot(conv_dist_df, aes(x = Dist_m)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_ribbon(aes(ymin = low, ymax = high, fill = Habitat), alpha = 0.25) +
    geom_line(aes(y = mean, color = Habitat), linewidth = 1.2) +
    scale_color_manual(values = level_colors, aesthetics = c("color", "fill")) +
    annotate("text", x = c(-5, 5), y = Inf, label = c("inside forest", "outside forest"), hjust = c(1, 0), vjust = 1.5, size = 3.5, color = "grey40") +
    labs(x = axis_labels["Dist_forest"], y = "Mean occupancy across species", color = NULL, fill = NULL) +
    theme_bw()
  ggsave(file.path(Fig_root, Fig_subdirs[[Lc2711_tags[["conversion"]]]], paste0("marginal_", Lc2711_tags[["conversion"]], "_habitat_split_dist_forest.png")), marginal_dist_conv, width = 8, height = 5.5, bg = "white")
  print(marginal_dist_conv)

  ## Context figure: precipitation, landscape canopy cover within 1.5 km and distance to the forest edge, side by side, with the y title on the left panel only and one shared legend above
  conv_plots <- marginal_plots[names(marginal_plots) == Lc2711_tags[["conversion"]]]
  conv_by_focal <- set_names(conv_plots, Lc2711_specs$focal_cont[Lc2711_specs$model_tag == Lc2711_tags[["conversion"]]])
  context_conv <- list(prec = conv_by_focal$Tot_prec + labs(x = "Annual precipitation (mm)"), cover = conv_by_focal$Cover_h1500 + labs(x = "Canopy cover within 1.5 km (%)"), dist = marginal_dist_conv + labs(x = "Distance to forest edge (m)")) %>%
    map(\(p) p + theme(axis.title = element_text(size = 11), legend.position = "top"))
  conv_legend <- cowplot::get_plot_component(context_conv$prec, "guide-box-top")
  context_conv <- map(context_conv, \(p) p + theme(legend.position = "none"))
  context_conv[c("cover", "dist")] <- map(context_conv[c("cover", "dist")], \(p) p + labs(y = NULL))
  context_conv_grid <- patchwork::wrap_plots(map(context_conv, \(p) p + theme(plot.tag.location = "margin")), ncol = 3) + patchwork::plot_annotation(tag_levels = "a")
  context_conv_fig <- cowplot::plot_grid(conv_legend, context_conv_grid, ncol = 1, rel_heights = c(0.08, 1))
  ggsave(file.path(Fig_root, Fig_subdirs[[Lc2711_tags[["conversion"]]]], paste0("marginal_", Lc2711_tags[["conversion"]], "_context_panel.png")), context_conv_fig, width = 12, height = 4.2, bg = "white")
  print(context_conv_fig)
}
