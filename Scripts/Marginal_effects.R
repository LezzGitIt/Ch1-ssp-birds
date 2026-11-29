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
## Species set of the "lc2711" fits: "97" (species detected on at least 19 visits) or "275" (all species, range-clipped)
Species_set <- "275"
# Stacked list the multi-season fits were built from (spOccupancy_temporal.R)
msOcc_l_path <- c(lc2711 = paste0("Derived/Rdata/Model_input/Stacked/msOcc_l_meta_", Species_set, "_lc2711.rds"), hab_fix = "Derived/Rdata/Model_input/Stacked/msOcc_l_meta_98_hab_fix_jit1cm.rds")[[Run_set]]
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
## Fits on the corrected land cover: the DAG base model (Multi_spp_100 row 145) for the habitat contrasts, the habitat-conversion model with silvopasture split by type (row 144) for the habitat contrasts and one figure per interaction, and the base model plus habitat by time (row 146) for the time trend
## Fit names (spOccupancy_temporal.R's fit tags) and which of them to plot, e.g. only the conversion model when the others are not fitted for this species set; each is found by species set and name, whatever its date
Lc2711_fit_tags <- c(base = "add_split_f2_inits", conversion = "full1500_f300_cw_split_f2_inits", time = "add_split_year_f2_inits")
Lc2711_models <- c("base", "conversion")
Lc2711_paths <- if (Run_set == "lc2711") map_chr(Lc2711_fit_tags[Lc2711_models], \(tag) find_fit(Species_set, tag)) else character(0)
# Figure tags carry the species count, so the two species sets' figures sit side by side
Lc2711_tags <- c(base = "add_split", conversion = "full1500_f300_cw_split", time = "add_split_year") %>% map_chr(\(tag) paste0(tag, "_", Species_set))
Lc2711_specs <- tribble(
  ~fit,          ~focal_cont,   ~focal_cat,
  "base",        NA,            "Habitat_split",
  "time",        "Year_cont",   "Habitat_split",
  "conversion",  NA,            "Habitat_split",
  "conversion",  "Cover_h1500", "Habitat_split",
  "conversion",  "Ssp_cw",      "Habitat_split",
  "conversion",  "Tot_prec",    "Habitat_split"
) %>%
  filter(fit %in% Lc2711_models) %>%
  mutate(model_tag = Lc2711_tags[fit], Occ_mod_path = Lc2711_paths[fit], .before = 1) %>%
  select(model_tag, Occ_mod_path, focal_cont, focal_cat)
if (Run_set == "lc2711") plot_specs <- Lc2711_specs
# Canopy-weighted silvopasture within 300 m per survey (written by the silvopasture-canopy script), for the canopy-weighted fits
Ssp_canopy_path <- "Derived/Excels/Ssp_canopy_by_survey.csv"
# Figures go to a subfolder of Fig_root by model family: the habitat-conversion model the scenarios use, the earlier scale-of-effect fits, and (any tag not listed) the hinge-coded model set with its multi-panel figures
Fig_root <- "Figures/Marginal_effects"
Fig_subdirs <- c(soe_full1500_f300_cw = "Habitat_conversion", set_names(c("Habitat_conversion", "Base_model", "Base_model"), Lc2711_tags[c("conversion", "base", "time")]), soe_ctx1500 = "Scale_of_effect", soe_ctx1500_noht = "Scale_of_effect", soe_full1500 = "Scale_of_effect", soe_full1500_f300_rip = "Scale_of_effect")
Hinge_dir <- file.path(Fig_root, "Hinge_models")
walk(file.path(Fig_root, unique(c(Fig_subdirs, "Hinge_models"))), \(d) dir.create(d, showWarnings = FALSE, recursive = TRUE))
# Ring cover, woody canopy height and mean survey date per surveyed row (written by the scale-of-effect script), for the scale-of-effect fits, and the radius their terms use
Fit_covs_path <- "Derived/Excels/Scale_of_effect_fit_covs.csv"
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
# In-figure caption giving the model tag and plotting conventions; FALSE for figures captioned elsewhere, e.g. in a report
show_caption <- FALSE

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
level_labels <- c(Pastizales = "Pasture", Ssp = "Silvopasture", Live_fence = "Live fence", Dispersed_trees = "Dispersed trees", Bosque = "Forest", N = "Not in forest", Y = "In forest")
# The two silvopasture types as a light (live fence) and a dark (dispersed trees) shade of the silvopasture purple
level_colors <- c(Pasture = "#eda100", Silvopasture = "#6250d6", `Live fence` = "#a294f0", `Dispersed trees` = "#3d2a9e", Forest = "#008300")
axis_labels <- c(
  Dist_forest = "Distance to forest edge (m; negative = inside forest)", Tot_prec = "Annual precipitation (mm)",
  Year1 = "Year", Survey_date = "Year", Year_cont = "Year", ssp = "Silvopasture within 300 m (%)", Ssp_cw = "Silvopasture canopy within 300 m (%)", Canopy_cover = "Forest cover within 1 km (%)", Cover_h1500 = "Canopy cover within 1.5 km (%)",
  Habitat = "Habitat", Pc_start = "Start time (hours after midnight)", Prob_breed = "Breeding probability"
)
# Applied after back-transforming: offsets are added (Year1, in fits built before 2026-11-09, is stored as the two-digit first year of the year group; Survey_date is already in decimal years), divisors convert units (Pc_start is in seconds)
axis_offsets <- c(Year1 = 2000)
axis_divisors <- c(Pc_start = 3600)
# Axes labelled in whole years every 2 (time would otherwise get ticks such as 2012.5)
integer_axes <- c("Year1", "Survey_date", "Year_cont")

# Functions ---------------------------------------------------------------
# Fallback for a missing (NA) lookup value
`%|%` <- function(a, b) if (is.na(a)) b else unname(a)

# Covariate names in a formula term or design-matrix column name (e.g. "I(Pc_start^2)" gives "Pc_start")
extract_vars <- function(term) {
  setdiff(str_extract_all(term, "[A-Za-z][A-Za-z0-9_.]*")[[1]], c("I", "scale", "log", "exp", "sqrt"))
}

# One figure: predictions from one fitted model along focal_cont (by focal_cat), axes in original units, saved under Figures/Marginal_effects/ and printed; covs and scaling come from the data list, settings from the configuration
make_marginal_plot <- function(Occ_mod_path, model_tag, focal_cont, focal_cat, covs, scaling, response, settings, out_dir) {
  Occ_mod <- readRDS(Occ_mod_path)
  show_species <- settings$show_species %||% (is.null(focal_cat) || is.null(focal_cont) || settings$facet_by_cat)

  ## Model formula, rebuilt from the coefficient names so every fitted interaction is kept whatever the focal variables
  # Multi-season fits store X as a site x period x coefficient array
  X <- Occ_mod[[c(occupancy = "X", detection = "X.p")[[response]]]]
  model_cols <- if (length(dim(X)) == 3) dimnames(X)[[3]] else colnames(X)
  # Each side of a column name (split at ":") maps to its formula term: covariates and transformed terms stay intact, a dummy (e.g. "HabitatSsp") collapses to its covariate (the longest covariate name that prefixes it)
  model_terms <- map_chr(setdiff(model_cols, "(Intercept)"), \(col) {
    sides <- map_chr(strsplit(col, ":", fixed = TRUE)[[1]], \(side) {
      if (side %in% names(covs) || (str_detect(side, "\\(") && any(extract_vars(side) %in% names(covs)))) return(side)
      candidates <- names(covs)[startsWith(side, names(covs))]
      if (length(candidates) == 0) stop("Could not map model column '", side, "' to a covariate.")
      candidates[which.max(nchar(candidates))]
    })
    paste(sides, collapse = ":")
  }) %>% unique()
  form <- as.formula(paste("~", paste(model_terms, collapse = " + ")))
  model_vars <- unique(unlist(map(attr(terms(form), "term.labels"), extract_vars)))

  ## Prediction grid: focal_cont over its observed range (when restrict_to_observed, only among rows at each plotted level of focal_cat and at the held level of every other categorical covariate), crossed with the observed levels of focal_cat
  # Every other model variable is held at its fixed_vals value, else its mean (numeric), reference level (factor) or most common value
  held <- map(set_names(setdiff(model_vars, c(focal_cont, focal_cat))), \(v) {
    x <- covs[[v]]
    settings$fixed_vals[[v]] %||% if (is.numeric(x)) mean(x, na.rm = TRUE) else if (is.factor(x)) levels(x)[1] else names(which.max(table(x)))
  })
  held_cat <- keep(names(held), \(v) !is.numeric(covs[[v]]))
  # Rows observed at the held level of every non-focal categorical covariate
  in_held <- reduce(map(held_cat, \(v) as.character(covs[[v]]) == held[[v]]), `&`, .init = rep(TRUE, length(covs[[model_vars[1]]])))
  # Observed levels of focal_cat, in factor order
  cat_levels <- if (is.null(focal_cat)) NULL else intersect(levels(factor(covs[[focal_cat]])), unique(as.character(covs[[focal_cat]])))
  grid_over <- \(x) seq(min(x, na.rm = TRUE), max(x, na.rm = TRUE), length.out = settings$pred_n)
  pred_df <- if (is.null(focal_cont)) {
    tibble(!!focal_cat := cat_levels)
  } else if (is.null(focal_cat)) {
    tibble(!!focal_cont := grid_over(if (settings$restrict_to_observed) covs[[focal_cont]][in_held] else covs[[focal_cont]]))
  } else {
    map(cat_levels, \(k) {
      x <- if (settings$restrict_to_observed) covs[[focal_cont]][covs[[focal_cat]] == k & in_held] else covs[[focal_cont]]
      tibble(!!focal_cont := grid_over(x), !!focal_cat := k)
    }) %>% list_rbind()
  }
  # Categorical variables keep all their levels so model.matrix() builds their columns
  if (!is.null(focal_cat)) pred_df[[focal_cat]] <- factor(pred_df[[focal_cat]], levels = levels(factor(covs[[focal_cat]])))
  for (v in names(held)) pred_df[[v]] <- if (is.factor(covs[[v]])) factor(held[[v]], levels = levels(covs[[v]])) else held[[v]]
  # Non-focal hinge distance terms at each habitat's reference (metres, scaled by the distance SD): open habitats at the shared distance outside forest, forest at its reference depth; each term is 0 on the other side of the edge
  if (!is.null(settings$hinge_ref_m) && all(c("Dist_open", "Dist_inside") %in% names(held))) {
    hab_var <- intersect(c(focal_cat, "Habitat_split", "Habitat"), names(pred_df))[1]
    in_forest <- as.character(pred_df[[hab_var]]) == "Bosque"
    dist_sd <- filter(scaling, Process == "occupancy", Covariate == "Dist_forest")$SD
    pred_df$Dist_open <- if_else(in_forest, 0, settings$hinge_ref_m[["Dist_open"]] / dist_sd)
    pred_df$Dist_inside <- if_else(in_forest, settings$hinge_ref_m[["Dist_inside"]] / dist_sd, 0)
  }

  ## Design matrix with exactly the model's columns
  # Stops if a level in the data has no column in the model (e.g. a Mosaic level left in a list whose model was fit without it), which would otherwise be predicted silently as the reference level
  X0 <- model.matrix(form, data = pred_df)
  missing_cols <- setdiff(model_cols, colnames(X0))
  extra_cols <- setdiff(colnames(X0), model_cols)
  if (length(missing_cols) > 0) stop("Prediction matrix lacks model columns: ", paste(missing_cols, collapse = ", "))
  if (length(extra_cols) > 0) stop("Prediction matrix has columns the model lacks (data and model do not match): ", paste(extra_cols, collapse = ", "))
  X0 <- X0[, model_cols, drop = FALSE]

  ## Predicted probabilities with random and spatial effects at 0, for every posterior draw and species (draws x species x predictions, the layout predict() returns); species coefficients are named "<coefficient>-<species>"
  coefs <- Occ_mod[[c(occupancy = "beta.samples", detection = "alpha.samples")[[response]]]]
  pred_samples <- vapply(Occ_mod$sp.names, \(sp) {
    plogis(as.matrix(coefs[, paste(colnames(X0), sp, sep = "-"), drop = FALSE]) %*% t(X0))
  }, matrix(0, nrow(coefs), nrow(X0))) %>%
    aperm(c(1, 3, 2))

  ## Per-species posterior means, and the community curve (mean across species within each draw, then quantiles)
  probs <- c((1 - settings$ci_level) / 2, 0.5, 1 - (1 - settings$ci_level) / 2)
  spp_mean <- t(apply(pred_samples, c(2, 3), mean))
  colnames(spp_mean) <- Occ_mod$sp.names
  species_df <- as_tibble(spp_mean) %>%
    mutate(.pred = row_number()) %>%
    pivot_longer(-.pred, names_to = "species", values_to = "mean") %>%
    left_join(mutate(pred_df, .pred = row_number()), by = ".pred")
  comm_quants <- apply(apply(pred_samples, c(1, 3), mean), 2, quantile, probs = probs)
  mean_df <- mutate(pred_df, .pred = row_number(), low = comm_quants[1, ], mean = comm_quants[2, ], high = comm_quants[3, ])

  ## Original units and display labels
  # Back-transform with the scaling saved next to the data list (left as is when focal_cont is not a scaled covariate); display names follow the order of the lookup, and levels without one keep their own
  focal_scaling <- if (is.null(focal_cont)) NULL else filter(scaling, Process == response, Covariate == focal_cont)
  to_display <- \(df) {
    if (!is.null(focal_cont) && nrow(focal_scaling) == 1) {
      df[[focal_cont]] <- (df[[focal_cont]] * focal_scaling$SD + focal_scaling$Mean) / (settings$axis_divisors[focal_cont] %|% 1) + (settings$axis_offsets[focal_cont] %|% 0)
    }
    if (!is.null(focal_cat)) {
      lab <- coalesce(unname(settings$level_labels[as.character(df[[focal_cat]])]), as.character(df[[focal_cat]]))
      df[[focal_cat]] <- factor(lab, levels = unique(c(intersect(settings$level_labels, lab), lab)))
    }
    df
  }
  species_df <- to_display(species_df)
  mean_df <- to_display(mean_df)
  # The configured palette when it covers every plotted level, otherwise ggplot's default hues
  plot_levels <- if (is.null(focal_cat)) NULL else levels(mean_df[[focal_cat]])
  plot_colors <- if (is.null(focal_cat)) NULL else if (all(plot_levels %in% names(settings$level_colors))) settings$level_colors[plot_levels] else setNames(scales::hue_pal()(length(plot_levels)), plot_levels)

  ## Plot
  x_var <- focal_cont %||% focal_cat
  if (is.null(focal_cont)) {
    # Categorical focal variable alone: species as grey jittered points, community mean + credible interval per level in the level colour
    marginal_plot <- ggplot(mean_df, aes(x = .data[[x_var]], y = mean, color = .data[[x_var]]))
    # Seeded jitter, so a rerun redraws the same figure
    if (show_species) marginal_plot <- marginal_plot + geom_point(data = species_df, color = "grey40", alpha = 0.3, size = 0.8, position = position_jitter(width = 0.15, height = 0, seed = 20261107))
    marginal_plot <- marginal_plot +
      geom_pointrange(aes(ymin = low, ymax = high), linewidth = 1, size = 0.8) +
      scale_color_manual(values = plot_colors, guide = "none") +
      theme_bw()
  } else {
    # Lines along focal_cont: bold community curve + credible ribbon per level, optional faint species curves, optional one panel per level; with no categorical variable, a single black curve
    cat_var <- focal_cat %||% ".level"
    if (is.null(focal_cat)) {
      mean_df[[cat_var]] <- species_df[[cat_var]] <- "All"
      plot_colors <- c(All = "black")
    }
    marginal_plot <- ggplot(mean_df, aes(x = .data[[x_var]]))
    if (show_species) {
      marginal_plot <- marginal_plot + geom_line(data = species_df, aes(y = mean, group = interaction(species, .data[[cat_var]]), color = .data[[cat_var]]), alpha = 0.12, linewidth = 0.3)
    }
    marginal_plot <- marginal_plot +
      geom_ribbon(aes(ymin = low, ymax = high, fill = .data[[cat_var]]), alpha = 0.25) +
      geom_line(aes(y = mean, color = .data[[cat_var]]), linewidth = 1.2) +
      scale_color_manual(values = plot_colors, aesthetics = c("color", "fill")) +
      theme_bw()
    if (settings$facet_by_cat) marginal_plot <- marginal_plot + facet_wrap(vars(.data[[cat_var]])) + theme(legend.position = "none")
    if (is.null(focal_cat)) marginal_plot <- marginal_plot + guides(color = "none", fill = "none")
  }
  if (x_var %in% settings$integer_axes) marginal_plot <- marginal_plot + scale_x_continuous(breaks = \(lims) seq(ceiling(lims[1]), floor(lims[2]), by = 2))

  y_lab <- c(occupancy = "Mean occupancy across species", detection = "Mean detection across species")[[response]]
  has_re <- isTRUE(Occ_mod[[c(occupancy = "muRE", detection = "pRE")[[response]]]])
  re_label <- c(occupancy = "with no spatial effect", detection = "")[[response]]
  if (has_re) re_label <- paste(c(occupancy = "at an average farm unit", detection = "for an average collector team")[[response]], re_label)
  caption <- sprintf("%s. Bold: mean across %d species, %g%% CrI, %s; other covariates at their mean or reference level.%s", model_tag, length(Occ_mod$sp.names), 100 * settings$ci_level, str_trim(re_label), if (show_species) " Faint: posterior mean of each species." else "")
  marginal_plot <- marginal_plot +
    labs(x = if (is.null(focal_cont)) NULL else settings$axis_labels[x_var] %|% x_var, y = y_lab, color = NULL, fill = NULL, caption = if (settings$show_caption) str_wrap(caption, 110) else NULL) +
    theme(plot.caption = element_text(hjust = 0))

  out_file <- paste0(out_dir, "/marginal_", paste(c(model_tag, tolower(c(focal_cat, focal_cont))), collapse = "_"), if (settings$facet_by_cat) "_facet" else "", ".png")
  ggsave(out_file, marginal_plot, width = 8, height = 5.5, bg = "white")
  print(marginal_plot)
  # The returned plot keeps this function's environment, so drop the fit and prediction array, or every kept plot holds its ~2 GB fit
  rm(Occ_mod, coefs, pred_samples, X)
  invisible(marginal_plot)
}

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
  # Canopy-weighted silvopasture within 300 m, scaled over the surveyed location-periods as in the fits, with its mean and SD added to the scaling table
  Ssp_cw_raw <- tibble(Id_survey = as.character(covs$Id_survey), Year_grp = as.character(covs$Year_grp)) %>%
    left_join(read_csv(Ssp_canopy_path, col_types = cols(Id_survey = "c", Year_grp = "c")) %>% select(Id_survey, Year_grp, Ssp_cw), by = c("Id_survey", "Year_grp"), relationship = "many-to-one") %>%
    pull(Ssp_cw)
  stopifnot(!anyNA(Ssp_cw_raw))
  covs$Ssp_cw <- (Ssp_cw_raw - mean(Ssp_cw_raw)) / sd(Ssp_cw_raw)
  scaling <- bind_rows(scaling, tibble(Process = "occupancy", Covariate = "Ssp_cw", Mean = mean(Ssp_cw_raw), SD = sd(Ssp_cw_raw)))
  # Scale-of-effect terms (ring cover and woody canopy height at Fit_covs_radius_m, mean survey date), scaled over the surveyed location-periods as in those fits, with their means and SDs added to the scaling table so the axis is back-transformed
  Fit_raw <- tibble(Id_survey = as.character(covs$Id_survey), Year_grp = as.character(covs$Year_grp), Season = as.character(covs$Season)) %>%
    left_join(read_csv(Fit_covs_path, col_types = cols(Id_survey = "c", Year_grp = "c", Season = "c")) %>% filter(Radius_m == Fit_covs_radius_m), by = c("Id_survey", "Year_grp", "Season"), relationship = "one-to-one") %>%
    select(Cover_pct, Height_m, Survey_date) %>%
    set_names(c(paste0(c("Cover_h", "Height_h"), Fit_covs_radius_m), "Survey_date"))
  stopifnot(!anyNA(Fit_raw))
  # Mean survey date is Survey_date in the earlier scale-of-effect fits and Year_cont (the long-term time trend) in later ones
  Fit_raw$Year_cont <- Fit_raw$Survey_date
  covs[names(Fit_raw)] <- map(Fit_raw, \(x) (x - mean(x)) / sd(x))
  scaling <- bind_rows(scaling, tibble(Process = "occupancy", Covariate = names(Fit_raw), Mean = map_dbl(Fit_raw, mean), SD = map_dbl(Fit_raw, sd)))
}

# Plot --------------------------------------------------------------------
plot_settings <- list(
  pred_n = pred_n, ci_level = ci_level, restrict_to_observed = restrict_to_observed, fixed_vals = fixed_vals, hinge_ref_m = hinge_ref_m,
  facet_by_cat = facet_by_cat, show_species = show_species, show_caption = show_caption, level_labels = level_labels, level_colors = level_colors,
  axis_labels = axis_labels, axis_offsets = axis_offsets, axis_divisors = axis_divisors, integer_axes = integer_axes
)
# NA in plot_specs means no focal variable of that kind
marginal_plots <- pmap(plot_specs, \(model_tag, Occ_mod_path, focal_cont, focal_cat) {
  make_marginal_plot(Occ_mod_path, model_tag, if (is.na(focal_cont)) NULL else focal_cont, if (is.na(focal_cat)) NULL else focal_cat, covs, scaling, response, plot_settings, file.path(Fig_root, Fig_subdirs[model_tag] %|% "Hinge_models"))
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
  ggsave(file.path(Fig_root, "Habitat_conversion", paste0("marginal_", Lc2711_tags[["conversion"]], "_habitat_split_dist_forest.png")), marginal_dist_conv, width = 8, height = 5.5, bg = "white")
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
  ggsave(file.path(Fig_root, "Habitat_conversion", paste0("marginal_", Lc2711_tags[["conversion"]], "_context_panel.png")), context_conv_fig, width = 12, height = 4.2, bg = "white")
  print(context_conv_fig)
}
