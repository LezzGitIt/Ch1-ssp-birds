## PhD birds in silvopastoral landscapes ##
# NMDS of bird community composition by Habitat (Pastizales/Ssp/Bosque) in Meta, built from posterior draws of the fitted occupancy model's latent occupancy state (z.samples; or the occupancy probabilities, psi.samples, via community_state) rather than raw detections. A reference ordination is fit on the across-draw mean *dissimilarity matrix* (each draw's own Bray-Curtis distance matrix, averaged element-wise - not a distance matrix computed from the mean occupancy data, which isn't equivalent since Bray-Curtis is a nonlinear function of the input); each individual posterior draw is ordinated separately and Procrustes-rotated onto that reference, so the K per-habitat ellipses show how much the model's own estimation uncertainty shifts community composition, all on one comparable set of axes.

# User toggles ------------------------------------------------------------
# Species set ("97" = species detected on at least 19 visits, "271" = all species, range-clipped) and the fit to ordinate (spOccupancy_temporal.R's fit tag), on the land cover as corrected on 2026-11-27
Species_set <- "271"
Fit_tag <- "add_split_year_f2_inits"  # 271: the habitat-by-time fit (no 271 base fit yet); its z draws give nearly the same communities as the base model's
K <- 50       # number of posterior draws to ordinate
# Community state ordinated: "z" = the latent occupancy states (presence/absence per draw, imputing undetected presences), "psi" = the occupancy probabilities (smooth, so they can be compared with the habitat-conversion scenario ordination, which needs psi because z cannot respond to a counterfactual); "psi" adds '_psi' to every cache, table and figure name
community_state <- "z"
nmds_k <- 3   # number of NMDS dimensions
seed <- 123   # for reproducible draw selection & metaMDS random starts
try_n <- 10   # metaMDS random starts (increase for a more stable final solution)
trymax_n <- 20

# TRUE = full species-name text cloud (every species at/above species_min_sites sites, the
# cluttered version); FALSE = drop that layer entirely and keep only the representative-species
# photos/labels, for a cleaner presentation figure. Also controls the export filename below.
show_species_labels <- FALSE
# TRUE = every species as a small unlabelled cross at its NMDS position (photographed species larger, so each photo's line ends on a visible mark); crosses keep species apart from the round site points
show_species_points <- TRUE

# TRUE = drop any individual posterior draw whose own metaMDS fit is degenerate (stress at/below
# stress_degenerate_threshold - an overfit, uninformative solution, not a genuinely good one) or
# exceeds stress_max_threshold (vegan's standard "not interpretable" ceiling), from every
# downstream calculation and plot layer (ellipses, species/site positions, stability diagnostics),
# not just the printed summary - FALSE keeps all K draws as fit, degenerate ones included.
exclude_bad_draws <- TRUE
# The observed degenerate draws in this model's K=50 fit sit at stress ~ 8e-05, orders of
# magnitude below the good cluster (~0.18-0.21) - 0.01 sits safely in the gap between them.
stress_degenerate_threshold <- 0.01
stress_max_threshold <- 0.2

if(nmds_k == 2){
  axes_names <- c("NMDS1", "NMDS2")
} 

if(nmds_k == 3){
  axes_names <- c("NMDS1", "NMDS2", "NMDS3")
}


# Environmental gradients the talk slides draw on the 97-species NMDS (forest within 300 m along NMDS1, rainfall and canopy height within 1.5 km along NMDS2), with the sign of each one's Spearman correlation with its axis in that figure; every run prints the correlations and warns if a sign or axis no longer matches, as the slides' hand-drawn gradient arrows would then be wrong
gradient_axes <- c(Forest_300 = "NMDS1", Tot_prec = "NMDS2", Height_h1500 = "NMDS2")
gradient_signs_97 <- c(Forest_300 = 1, Tot_prec = 1, Height_h1500 = 1)

# Habitat grouping: "Habitat" (pasture / silvopasture / forest) or "Habitat_split" (silvopasture split into live fence and dispersed trees, for fits with that term), one ellipse per group
habitat_var <- "Habitat_split"
# Habitat palette, gold / violet / green, chosen 2026-11-07 because blue and green looked too similar; validated with the dataviz skill (all-pairs colour-blind separation 16, normal vision 30); the split shows the two silvopasture types as a light (live fence) and a dark (dispersed trees) shade of the silvopasture purple
# Riparian forest as its own group (forest locations labeled riparian in the wrangling repo's site table, sky blue as in the marginal-effects figures), applied after the ordination, which it does not change; the landscape-metrics table maps survey IDs to location codes
split_riparian <- TRUE
Lsm_path <- "../Farm_diversity/Derived/Excels/Event_covs_lsm.csv"
Site_covs_path <- "../Ssp-bird-data-wrangling/Derived/Excels/Site_covs.csv"
habitat_colors <- if (habitat_var == "Habitat_split") c(Pasture = "#eda100", `Live fence` = "#a294f0", `Dispersed trees` = "#3d2a9e", Forest = "#008300", if (split_riparian) c(`Forest (riparian)` = "#56B4E9")) else c(Pasture = "#eda100", Silvopasture = "#6250d6", Forest = "#008300")

# Ellipse level - NULL = plain, unscaled SD ellipse (the standard "ellipses based on the SD of
# point scores" convention - a dispersion marker, not a coverage claim; points falling outside
# it are normal and expected). Set to e.g. 0.95 instead for a chi-square-scaled X% concentration
# ellipse - see conc_ellipse() below for why that's not the same as "X% SD" and why NULL is the
# better default for this particular plot.
ellipse_level <- NULL
# Species outside all three ellipses are re-classified against the same ellipses enlarged by this factor (2 = twice the radius; not plotted), to show which habitat they lean towards
ellipse_wide_scale <- 2

# Drop species predicted present at fewer than this many sites (mean across the K draws) from
# the plotted labels, to declutter - set to 0 to keep everyone
species_min_sites <- 10

set.seed(seed)

# Libraries -----------------------------------------------------------------
library(tidyverse)
library(vegan)
library(ggrepel)
library(ggimage)
library(magick)
source("Scripts/spOcc_fns.R")

# Load data -----------------------------------------------------------------
# model_tag names the cache, so a different model never reads another model's ordinations; once the cache holds the ordinations together with the species names, each site's habitat and each species' presence counts, everything below runs from the cache alone, so the fit (271: remote only) is read only to build a missing piece
## The species set's current fit name (current_fits in spOcc_fns.R)
Fit_tag <- paste0(Fit_tag, current_fits[[Species_set]]$fit_suffix)
model_tag <- paste0(Fit_tag, "_", Species_set, if (community_state == "psi") "_psi")
nmds_cache <- paste0("Derived/Rdata/nmds/nmds_habitat_", model_tag, "_posterior_K", K, "_dim", nmds_k, "_distavg.rds")
cached <- if (file.exists(nmds_cache)) readRDS(nmds_cache) else list()

# metaMDS's distance-matrix computation scales ~O(n^2), so K + 1 fits on ~460-row matrices are
# much cheaper in total than the single fit on a 4600-row stacked matrix this script used
# previously (~70 min - see Project_notes.md). Fitted independently, each draw's solution has
# an arbitrary axis rotation/reflection, so it's Procrustes-rotated onto the reference (below)
# before its ellipse is comparable to the others.
#
# fit_nmds() accepts either a raw community matrix (per-draw fits below, which still needs
# distance = "bray" to compute its own dissimilarity matrix internally) or an already-computed
# dissimilarity object (the reference fit, dist_mean, is passed as one) - metaMDS dispatches on
# the input's class either way and confirmed to give identical stress either path.
fit_nmds <- function(mat) {
  metaMDS(mat, k = nmds_k, distance = "bray", autotransform = FALSE, try = try_n, trymax = trymax_n, trace = 0)
}

if (!all(c("nmds_ref", "nmds_draws", "sp_names", "site_meta", "draw_site_counts") %in% names(cached))) {
  # Fitted model and the data list it was fitted to (stacked msOcc_l_* or multi-season tmsOcc_l_*)
  Occ_mod <- readRDS(find_fit(Species_set, Fit_tag))
  state_samples <- Occ_mod[[paste0(community_state, ".samples")]]
  data_l <- readRDS(paste0("Derived/Rdata/Model_input/Temporal/tmsOcc_l_meta_", Species_set, "_", current_fits[[Species_set]]$data_tag, ".rds"))

  ## Build per-draw community matrices ----
  # K draws evenly spaced across the posterior, rather than random, for even coverage
  draw_idx <- round(seq(1, dim(state_samples)[1], length.out = K))
  # One community (row) per surveyed location x period, as in the stacked fits; a multi-season fit's z is draws x species x location x period and also holds draws for unsurveyed periods (no data there), which are dropped
  if (length(dim(state_samples)) == 4) {
    n_loc <- dim(data_l$y)[2]
    surveyed <- which(apply(!is.na(data_l$y[1, , , , drop = FALSE]), c(2, 3), any), arr.ind = TRUE)
    site_meta <- tibble(Id_survey = dimnames(data_l$y)[[2]][surveyed[, 1]], Period = dimnames(data_l$y)[[3]][surveyed[, 2]], Habitat = data_l$occ.covs$Habitat[surveyed[, 1]])
    # Each location-period's value of the gradient covariates (scaled, as fitted), from the fit's design matrix (locations x periods x terms)
    site_meta[names(gradient_signs_97)] <- map(names(gradient_signs_97), \(v) Occ_mod$X[cbind(surveyed[, 1], surveyed[, 2], match(v, dimnames(Occ_mod$X)[[3]]))])
    state_draws <- state_samples[draw_idx, , , , drop = FALSE]
    dim(state_draws) <- c(length(draw_idx), dim(state_draws)[2], prod(dim(state_draws)[3:4]))
    state_draws <- state_draws[, , (surveyed[, 2] - 1) * n_loc + surveyed[, 1], drop = FALSE]
  } else {
    site_meta <- data_l$occ.covs[, c("Id_survey", "Habitat")]
    state_draws <- state_samples[draw_idx, , , drop = FALSE]
  }
  # Habitat_split: each location's silvopasture type, read from the fit's habitat dummies (the data list carries only Habitat); multi-season fits only
  if (habitat_var == "Habitat_split") {
    stopifnot(length(dim(Occ_mod$X)) == 3)
    split_cols <- paste0("Habitat_split", c("Live_fence", "Dispersed_trees", "Bosque"))
    loc_split <- c("Pastizales", "Live_fence", "Dispersed_trees", "Bosque")[1 + apply(Occ_mod$X[, 1, split_cols], 1, \(r) if (any(r == 1)) which(r == 1) else 0)]
    stopifnot(identical(loc_split %in% c("Live_fence", "Dispersed_trees"), as.character(data_l$occ.covs$Habitat) == "Ssp"))
    site_meta$Habitat <- loc_split[match(site_meta$Id_survey, dimnames(data_l$y)[[2]])]
  }
  # This data is already Meta-department-only (Department == "Meta" for every row); just exclude Mosaic
  site_idx <- which(site_meta$Habitat != "Mosaic")
  site_meta <- site_meta[site_idx, ]
  state_draws <- state_draws[, , site_idx, drop = FALSE] # K x species x sites
  # Translate to English for the figure - recoded here (not just in the legend labels) so every downstream Habitat-grouped object (ellipses, species_candidates, etc.) already carries the English term, with nothing left keyed to the Spanish original.
  site_meta$Habitat <- recode(site_meta$Habitat, Pastizales = "Pasture", Ssp = "Silvopasture", Live_fence = "Live fence", Dispersed_trees = "Dispersed trees", Bosque = "Forest")

  draw_comm <- function(i) {
    mat <- t(state_draws[i, , ])
    colnames(mat) <- Occ_mod$sp.names
    mat
  }
  comm_l <- map(seq_len(K), draw_comm)
  cached$sp_names <- Occ_mod$sp.names
  cached$site_meta <- site_meta
  # Number of sites each species is present at, per draw (draws x species), for dropping rarely predicted species from the labels below
  cached$draw_site_counts <- do.call(rbind, map(comm_l, colSums))

  ## Fit one reference ordination + K per-draw ordinations ----
  if (is.null(cached$nmds_ref)) {
    # Every draw's matrix has the same sites x species shape, in the same order, which is what makes the Procrustes alignment below valid. A site with no species in a draw (a valid posterior state, e.g. a pasture survey with no detections) is at Bray-Curtis 1 from every other site, but two empty sites in one draw give an undefined 0/0 distance
    empty_sites <- apply(state_draws, c(1, 3), sum) == 0
    if (any(rowSums(empty_sites) > 1)) stop("A draw has two or more sites with no species present, so their Bray-Curtis distance is undefined")
    if (any(empty_sites)) message(sum(empty_sites), " site x draw combinations have no species present (Bray-Curtis 1 to every other site)")

    # Reference dissimilarity matrix: average of the K draws' own Bray-Curtis distance matrices, not
    # a distance matrix computed from the mean occupancy data (comm_mean) - averaging *after*
    # computing dissimilarities avoids relying on distance-of-the-mean == mean-of-the-distances,
    # which doesn't hold in general for a nonlinear dissimilarity like Bray-Curtis. Computed from all
    # K draws as fit (not just the retained ones below) - a draw's fitting degeneracy is a property
    # of how well metaMDS could resolve its distance matrix, not evidence that the distance matrix
    # itself is invalid, so there's no principled reason to exclude it from the reference average.
    dist_l <- map(comm_l, ~ vegdist(.x, method = "bray"))
    dist_mean <- Reduce(`+`, dist_l) / length(dist_l)
    cached$nmds_ref <- fit_nmds(dist_mean)
    cached$nmds_draws <- map(comm_l, fit_nmds)
  }
  # A cache made before the site details were stored must describe the same sites in the same order
  stopifnot(nrow(scores(cached$nmds_ref, display = "sites")) == nrow(site_meta), nrow(scores(cached$nmds_draws[[1]], display = "species")) == length(cached$sp_names))
  dir.create(dirname(nmds_cache), showWarnings = FALSE, recursive = TRUE)
  saveRDS(cached, nmds_cache)
  rm(Occ_mod, state_samples, state_draws, comm_l)
}
## Caches written before the gradient covariates were stored get them from the fit's design matrix (locations x periods x terms), which the slim copy also holds, so the ordinations are not redone where only the slim copy is on this machine
if (!all(names(gradient_signs_97) %in% names(cached$site_meta))) {
  X_fit <- readRDS(find_fit(Species_set, Fit_tag, slim_ok = TRUE))$X
  y_dimnames <- dimnames(readRDS(paste0("Derived/Rdata/Model_input/Temporal/tmsOcc_l_meta_", Species_set, "_", current_fits[[Species_set]]$data_tag, ".rds"))$y)
  site_cells <- cbind(match(cached$site_meta$Id_survey, y_dimnames[[2]]), match(cached$site_meta$Period, y_dimnames[[3]]))
  stopifnot(!anyNA(site_cells))
  cached$site_meta[names(gradient_signs_97)] <- map(names(gradient_signs_97), \(v) X_fit[cbind(site_cells, match(v, dimnames(X_fit)[[3]]))])
  saveRDS(cached, nmds_cache)
  rm(X_fit)
}
nmds_ref <- cached$nmds_ref
nmds_draws <- cached$nmds_draws
sp_names <- cached$sp_names
site_meta <- cached$site_meta
draw_site_counts <- cached$draw_site_counts
nmds_ref # stress < 0.2 is interpretable, < 0.1 is ideal - bump nmds_k if too high

# Flag/exclude degenerate and high-stress individual draws ------------------
# A draw's own metaMDS fit can be degenerate (stress ~ 0) when that draw's community matrix
# happens to have many duplicate/near-identical site rows relative to nmds_k's dimensionality -
# vegan's own "stress is (nearly) zero: you may have insufficient data" warning at fit time is
# exactly this. A near-zero-stress solution isn't a good fit, it's an uninformative one (fit
# nearly perfectly because there was little real distance structure to resolve), so it shouldn't
# be averaged in alongside genuinely good draws. Flagged separately from the standard stress > 0.2
# "not interpretable" ceiling, since they're opposite failure modes, then both are excluded
# together if exclude_bad_draws is TRUE. The reference fit (nmds_ref, fit on dist_mean - the
# averaged dissimilarity matrix of all K original draws, cached) is left as-is either way - it's
# only the per-draw alignment target, and a single draw's fitting degeneracy doesn't make that
# draw's own distance matrix invalid.
draw_stress_all <- map_dbl(nmds_draws, "stress")
degenerate_draws <- which(draw_stress_all <= stress_degenerate_threshold)
high_stress_draws <- which(draw_stress_all > stress_max_threshold)
bad_draws <- union(degenerate_draws, high_stress_draws)

if (length(degenerate_draws) > 0) {
  warning(sprintf(
    "%d of %d posterior draws had a degenerate NMDS fit (stress <= %g): draw(s) %s.",
    length(degenerate_draws), K, stress_degenerate_threshold, paste(degenerate_draws, collapse = ", ")
  ), immediate. = TRUE, call. = FALSE)
}
if (length(high_stress_draws) > 0) {
  warning(sprintf(
    "%d of %d posterior draws exceeded the stress > %.2f 'not interpretable' threshold: draw(s) %s.",
    length(high_stress_draws), K, stress_max_threshold, paste(high_stress_draws, collapse = ", ")
  ), immediate. = TRUE, call. = FALSE)
}

if (exclude_bad_draws && length(bad_draws) > 0) {
  nmds_draws <- nmds_draws[-bad_draws]
  draw_site_counts <- draw_site_counts[-bad_draws, , drop = FALSE]
  cat(sprintf(
    "Excluded %d of %d posterior draws (degenerate and/or stress > %.2f) from all downstream calculations and plots - %d draws remain.\n",
    length(bad_draws), K, stress_max_threshold, length(nmds_draws)
  ))
}

# Align each draw's site AND species scores onto the reference --------------
# An independently-fit NMDS solution's axes are only unique up to rotation/reflection, so each
# draw is Procrustes-rotated onto the reference before it's comparable to the others - the
# reference itself is only a stable, non-arbitrary alignment target now, not shown directly
# (fitting NMDS on the mean occupancy matrix does NOT give the average of the K draws' site
# positions, since NMDS is nonlinear - so "the mean" below is instead computed by averaging
# the K *aligned* draws' own positions). The same rotation fitted from a draw's site scores is
# applied to that draw's species scores via predict.procrustes(), since both live in the same
# pre-rotation coordinate space - this is what lets species positions be averaged the same way.
aligned <- map(nmds_draws, function(nmds_i) {
  pro <- procrustes(nmds_ref, nmds_i, symmetric = FALSE)
  list(sites = pro$Yrot, species = predict(pro, newdata = scores(nmds_i, display = "species")))
})
# NMDS axes are only defined up to reflection and each species set is aligned to its own reference, so the axes are signed to match the 97-species figure: NMDS1 puts pasture left of forest, NMDS2 puts silvopasture below pasture and forest (NMDS3, not plotted, left as fit)
site_mean <- reduce(map(aligned, "sites"), `+`) / length(aligned)
is_ssp <- site_meta$Habitat %in% c("Live fence", "Dispersed trees", "Silvopasture")
## Each axis is signed on its own (reflecting one NMDS axis leaves the others unchanged), and every draw, site and species gets the same signs, so no layer can end up mirrored against another
forest_vs_pasture <- colMeans(site_mean[site_meta$Habitat == "Forest", , drop = FALSE]) - colMeans(site_mean[site_meta$Habitat == "Pasture", , drop = FALSE])
others_vs_ssp <- colMeans(site_mean[!is_ssp, , drop = FALSE]) - colMeans(site_mean[is_ssp, , drop = FALSE])
## metaMDS rotates each solution to principal components, so the axes can swap meaning between species sets; the signing rules only reproduce the 97-species layout if NMDS1 is still the pasture-to-forest axis and NMDS2 still separates silvopasture
if (which.max(abs(forest_vs_pasture)) != 1 || abs(others_vs_ssp[2]) < 0.05) stop("NMDS axes no longer match the 97-species layout (forest minus pasture centroid by axis: ", paste(round(forest_vs_pasture, 2), collapse = ", "), "; non-silvopasture minus silvopasture on NMDS2: ", round(others_vs_ssp[2], 2), "), so set axis_signs by hand after looking at the ordination")
axis_signs <- c(sign(forest_vs_pasture[1]), sign(others_vs_ssp[2]), rep(1, nmds_k - 2))
aligned <- map(aligned, \(a) map(a, \(m) sweep(m, 2, axis_signs, `*`)))
# Riparian forest relabeled only now, so the axis signing above still compares all forest with pasture
if (split_riparian) {
  # The multi-season sites are the stacked list's location codes (Id_survey_no_dc), so the label is looked up through the stacked rows' survey IDs, as in the fitting script
  stacked_oc <- as_tibble(readRDS(paste0("Derived/Rdata/Model_input/Stacked/msOcc_l_meta_", Species_set, "_", current_fits[[Species_set]]$data_tag, ".rds"))$occ.covs)
  riparian_sites <- stacked_oc %>% mutate(Riparian = riparian_forest(Habitat, Id_survey, Lsm_path, Site_covs_path)) %>% summarise(Riparian = max(Riparian), .by = Id_survey_no_dc) %>% filter(Riparian == 1) %>% pull(Id_survey_no_dc) %>% as.character()
  is_riparian <- site_meta$Habitat == "Forest" & site_meta$Id_survey %in% riparian_sites
  site_meta$Habitat[is_riparian] <- "Forest (riparian)"
  cat("Riparian forest location-periods:", sum(is_riparian), "of", sum(site_meta$Habitat %in% c("Forest", "Forest (riparian)")), "forest location-periods\n")
}

# Per-draw aligned site scores, for the K thin ellipses
draw_scores <- imap(aligned, function(a, i) {
  a$sites %>%
    as_tibble(.name_repair = ~ axes_names) %>%
    bind_cols(site_meta) %>%
    mutate(draw = i)
}) %>% list_rbind()

# Mean site/species positions, averaged across the K aligned draws (not read off the
# reference fit directly - see note above)
mean_site_scores <- map(aligned, "sites") %>%
  reduce(`+`) %>%
  (\(x) x / length(aligned))() %>%
  as_tibble(.name_repair = ~ axes_names ) %>%
  bind_cols(site_meta)

# Gradient check ----------------------------------------------------------------
# Spearman correlation of each gradient covariate with the mean site scores on its axis; a sign that differs from the 97-species figure means the gradient runs the other way, and a weak correlation means it has moved to another axis
gradient_rho <- tibble(Covariate = names(gradient_signs_97), Axis = gradient_axes[Covariate], Rho = map2_dbl(Covariate, Axis, \(v, a) cor(mean_site_scores[[a]], mean_site_scores[[v]], method = "spearman")), Sign_97 = gradient_signs_97)
cat("\nEnvironmental gradients along the NMDS axes (Spearman correlation with the mean site scores):\n")
print(gradient_rho)
if (any(sign(gradient_rho$Rho) != gradient_rho$Sign_97 | abs(gradient_rho$Rho) < 0.3, na.rm = TRUE)) warning("An environmental gradient no longer runs along its axis in the same direction as in the 97-species NMDS, so the slides' gradient arrows do not fit this figure (see the table above)", immediate. = TRUE, call. = FALSE)

species_scores <- map(aligned, "species") %>%
  reduce(`+`) %>%
  (\(x) x / length(aligned))() %>%
  as_tibble(.name_repair = ~ axes_names) %>%
  mutate(Species = sp_names)

# Mean number of sites each species is predicted present at, across the retained draws (fewer
# than K if exclude_bad_draws dropped any) - used to drop rarely-predicted species from the
# plotted labels below (species/site order is fixed and shared across the draws, so this lines up
# positionally with species_scores$Species)
species_site_counts <- colMeans(draw_site_counts)

# Representative species photos ----------------------------------------------
# Drop a PNG named "<Species_with_underscores>.png" into Figures/Species_images/ to illustrate it
# on the plot, then add its placement to `species_photo_offsets` below - an (x, y) nudge in NMDS
# units, added to that species' own true position, giving the offset position the photo (and its
# label) are drawn at. A thin line connects the photo back to the species' true point. Placement
# is manual on purpose: with only a handful of curated photos, picking where each one goes (e.g.
# alternating up/down within an ellipse, away from other species' labels) is a quick call to make
# by eye against the real plot, and not worth automating for this few. `species_true_coords`
# below prints each photographed species' real (unoffset) position every run, to read off when
# choosing/updating offsets. geom_image() preserves each photo's own aspect ratio automatically.
species_photo_dir <- "Figures/Species_images"
default_photo_size <- 0.17   # fraction of plot width - bump up/down to resize all photos at once
photo_label_gap <- 0.1        # NMDS units between a photo and its name label, drawn just below it
# Panel limits (NMDS units), set by hand so every photo sits wholly inside the panel; check them against the photo offsets whenever either changes
plot_xlim <- c(-1.3, 0.95)
plot_ylim <- c(-1.2, 0.75)

# photo_size defaults to default_photo_size for every row below; override individual rows (e.g.
# Tyrannus_melancholicus here) to size one photo differently from the rest.
species_photo_offsets <- tribble(
  ~Species,                 ~x_offset, ~y_offset, ~photo_size,
  "Sturnella_magna",        -0.13,     -0.6,      default_photo_size,
  "Vanellus_chilensis",     -0.3,      0.6,       default_photo_size,
  "Caracara_cheriway",       0,        0.5,       default_photo_size,
  "Tyrannus_melancholicus", -0.2,      -0.52,     default_photo_size * 0.7,
  "Euphonia_laniirostris",   0.1,      -0.68,     default_photo_size,
  "Ramphocelus_carbo",       0.1,      -0.72,     default_photo_size * 1.2,
  "Thryophilus_rufalbus",    0.4,      -0.45,     default_photo_size * 1.2,
  "Coragyps_atratus",       -0.24,     -0.92,     default_photo_size,
  "Cercomacroides_tyrannina", 0.4,      0.1,      default_photo_size,
)

species_photo_files <- list.files(species_photo_dir, pattern = "\\.png$", full.names = FALSE)
species_photo_names <- str_remove(species_photo_files, "\\.png$")

# Per-species spread across the K individual (pre-averaging) draws, plus how many sites each is
# predicted present at on average - a species whose position swings widely draw-to-draw is a
# signal its plotted position is more noise than compositional signal, most often because it's
# only rarely predicted present (few occupied sites means each draw's occupancy pattern for it
# can look quite different, and the mean position across draws inherits that instability).
species_score_spread <- imap(aligned, ~ as_tibble(.x$species, .name_repair = ~ axes_names) %>%
  mutate(Species = sp_names, draw = .y)) %>%
  list_rbind() %>%
  summarise(NMDS1_sd = sd(NMDS1), NMDS2_sd = sd(NMDS2), .by = Species)

species_true_coords <- species_scores %>%
  filter(Species %in% intersect(species_photo_offsets$Species, species_photo_names)) %>%
  left_join(species_score_spread, by = "Species") %>%
  mutate(mean_sites_occupied = species_site_counts[match(Species, sp_names)])
cat("Representative species - true NMDS position, draw-to-draw SD, and mean sites occupied (for setting/updating offsets, and for judging how stable a position is):\n")
print(species_true_coords, n = Inf)

species_photos <- species_photo_offsets %>%
  filter(Species %in% species_photo_names) %>%
  left_join(species_scores, by = "Species") %>%
  mutate(
    path = file.path(species_photo_dir, paste0(Species, ".png")),
    x_img = NMDS1 + x_offset,
    y_img = NMDS2 + y_offset,
    y_label = y_img - photo_label_gap,
    Species_label = str_replace_all(Species, "_", " ")
  )

# Species text labels - species with a photo get a fixed label anchored under their photo
# instead (below), so leave them out of the general repelled-label pool to avoid a second,
# competing label for the same species floating elsewhere on the plot.
species_scores_plot <- species_scores %>%
  filter(species_site_counts >= species_min_sites, !Species %in% species_photos$Species) %>%
  mutate(Species_label = str_replace_all(Species, "_", " "))

# Stress diagnostic ---------------------------------------------------------
# Per the vegan rule of thumb, stress < 0.2 is interpretable, < 0.1 is ideal - if the mean or
# several individual draws exceed 0.2, that's a signal nmds_k needs to go up (e.g. 2 -> 3).
# nmds_draws has already had any degenerate/high-stress draws removed above (if
# exclude_bad_draws), so this reports on the retained draws actually used below, not all K fit.
draw_stress <- map_dbl(nmds_draws, "stress")
cat(sprintf(
  "Stress across %d retained draws (of %d fit): mean = %.3f, range = [%.3f, %.3f], %d draws > 0.2\n",
  length(nmds_draws), K, mean(draw_stress), min(draw_stress), max(draw_stress), sum(draw_stress > 0.2)
))

# Ellipses: K per-draw (thin) + 1 averaged "mean" per habitat (bold) --------
# vegan::ordiellipse(kind = "sd") draws a *dispersion* ellipse of the site scores - NOT vegan's
# kind = "se", which is a much smaller ellipse for the uncertainty in the group *centroid's*
# location (shrinks as sample size grows) - a different quantity we don't want here.
#
# level = NULL (the default) reproduces the standard, widely-used convention (e.g. captioned as
# "ellipses based on the SD of point scores" in the literature): a plain, unscaled 1-SD ellipse
# - vegan's own default when `conf` isn't supplied to ordiellipse(). This is a purely descriptive
# dispersion marker, not a coverage claim, and it's normal/expected for many points to fall
# outside it.
# level = 0.95 (or any 0-1 value) instead scales by sqrt(qchisq(level, df = 2)) - the correct 2D
# concentration-ellipse radius (confirmed straight from vegan's source, `getAnywhere("ordiellipse")`
# - not literally "level SD"; 0.95 is ~2.45x SD, not 1.96, a 1D constant, not the 2D one). Tried
# on this project's actual data: because these ellipses are fit to the very same points they're
# plotted against (and posterior-draw-averaged NMDS scores are typically thinner-tailed than a
# true bivariate normal), a nominal 95% ellipse here enclosed ~97-99% of the points it was
# estimated from, not 95% - technically correct math, but not a very discriminating picture.
# Matching the field convention (unscaled SD) is the better default for this plot.
#
# ggordiplots::gg_ordiplot() (a thin wrapper around this same vegan machinery) was tried first
# but reproducibly errors even on this project's current, well-behaved data (traced into its
# own `with(df_ord[...], veganCovEllipse(...))` line - it expects a *live* ordination object to
# call vegan::scores()/vegan::ordiellipse() on directly, which we don't have here since these
# are Procrustes-aligned/posterior-averaged coordinates, not one fit's raw output). Calling
# vegan::ordiellipse() directly on the score matrix (draw = "none", so it just returns the
# per-group center/covariance/scale, doesn't plot) sidesteps that entirely and uses the same
# underlying vegan functions (ordiellipse + its internal veganCovEllipse polygon generator)
# gg_ordiplot itself would have used.
#
# ellipse_fit() stops at that per-group center/covariance/scale, without converting to a plotted
# polygon yet - so the bold "mean" ellipse below can be built by averaging the K per-draw fits
# themselves (center, covariance, and scale, each averaged element-wise across draws, per
# Habitat), not by re-fitting an ellipse to the K draws' already-averaged site positions
# (mean_site_scores). Averaging site positions before computing a dispersion ellipse mechanically
# shrinks the result - the same variance-reduction that makes a standard-error ellipse shrink
# with N - which is not what "the average of the 50 draws' own ellipses" means. ellipse_polygon()
# does the actual fit -> plotted-(x,y)-points conversion, shared by the thin per-draw ellipses
# and the bold averaged one.
ellipse_fit <- function(scores_mat, groups, level = NULL) {
  if (is.null(level)) {
    ordiellipse(scores_mat, groups = groups, kind = "sd", draw = "none")
  } else {
    ordiellipse(scores_mat, groups = groups, kind = "sd", conf = level, draw = "none")
  }
}

ellipse_polygon <- function(fit) {
  imap(fit, function(g, name) {
    vegan:::veganCovEllipse(g$cov, g$center, g$scale) %>%
      as_tibble(.name_repair = ~ c("x", "y")) %>%
      mutate(Group = name)
  }) %>% list_rbind()
}

draw_ellipse_fit <- ellipse_fit(
  as.matrix(draw_scores[, c("NMDS1", "NMDS2")]),
  groups = paste(draw_scores$Habitat, draw_scores$draw, sep = "_"),
  level = ellipse_level
)

draw_ellipses <- ellipse_polygon(draw_ellipse_fit) %>%
  mutate(Habitat = str_split_i(Group, "_", 1))

mean_ellipse_fit <- tibble(Group = names(draw_ellipse_fit)) %>%
  mutate(Habitat = str_split_i(Group, "_", 1)) %>%
  reframe(
    center = list(reduce(map(draw_ellipse_fit[Group], "center"), `+`) / n()),
    cov = list(reduce(map(draw_ellipse_fit[Group], "cov"), `+`) / n()),
    scale = mean(map_dbl(draw_ellipse_fit[Group], "scale")),
    .by = Habitat
  )

mean_ellipses <- pmap(mean_ellipse_fit, function(Habitat, center, cov, scale) {
  vegan:::veganCovEllipse(cov, center, scale) %>%
    as_tibble(.name_repair = ~ c("x", "y")) %>%
    mutate(Habitat = Habitat)
}) %>% list_rbind()

# Species inside each habitat ellipse ----------------------------------------
# A visual guide to how species spread through NMDS space, not a classification: a species is inside an ellipse when its squared Mahalanobis distance from the ellipse's centre is at most the ellipse's scale squared (the radius veganCovEllipse() draws), on NMDS1-2 as plotted
## Name each point's set of ellipses ("Silvopasture + Forest"), or "None"; fits is a list of center / cov / scale named by Habitat
ellipse_class <- function(points, fits) {
  inside <- map(fits[names(habitat_colors)], \(g) mahalanobis(points, g$center, g$cov) <= g$scale^2)
  pmap_chr(inside, \(...) { r <- c(...); if (any(r)) paste(names(habitat_colors)[r], collapse = " + ") else "None" })
}
## As plotted: mean species positions against the bold ellipses
mean_fits <- set_names(pmap(select(mean_ellipse_fit, center, cov, scale), list), mean_ellipse_fit$Habitat)
species_scores$Ellipse_class <- ellipse_class(as.matrix(species_scores[, c("NMDS1", "NMDS2")]), mean_fits)
## Per draw: each draw's species scores against that draw's own ellipses, for the posterior spread of the counts
draw_class_counts <- imap(aligned, \(a, i) tibble(Class = ellipse_class(a$species[, 1:2], set_names(draw_ellipse_fit[paste(names(habitat_colors), i, sep = "_")], names(habitat_colors)))) %>% count(Class)) %>%
  list_rbind(names_to = "draw") %>%
  complete(draw, Class, fill = list(n = 0))
ellipse_counts <- count(species_scores, Class = Ellipse_class, name = "As_plotted") %>%
  full_join(summarise(draw_class_counts, Draw_median = median(n), Draw_lower = quantile(n, 0.025), Draw_upper = quantile(n, 0.975), .by = Class), by = "Class") %>%
  mutate(As_plotted = replace_na(As_plotted, 0L)) %>%
  arrange(desc(As_plotted), Class)
write_csv(ellipse_counts, paste0("Derived/Excels/NMDS/nmds_ellipse_counts_", model_tag, ".csv"))
cat("\nSpecies inside each habitat ellipse (", if (is.null(ellipse_level)) "1 SD" else paste0(100 * ellipse_level, "%"), "; as plotted, and median / 95% interval over ", length(aligned), " draws):\n", sep = "")
print(ellipse_counts, n = Inf)
## Species outside all three ellipses, against the bold ellipses enlarged ellipse_wide_scale times (as plotted positions only)
wide_fits <- map(mean_fits, \(g) { g$scale <- g$scale * ellipse_wide_scale; g })
outside_counts <- species_scores %>%
  filter(Ellipse_class == "None") %>%
  mutate(Class = ellipse_class(cbind(NMDS1, NMDS2), wide_fits)) %>%
  count(Class, name = "As_plotted") %>%
  arrange(desc(As_plotted), Class)
write_csv(outside_counts, paste0("Derived/Excels/NMDS/nmds_ellipse_counts_outside_x", ellipse_wide_scale, "_", model_tag, ".csv"))
cat("\nSpecies outside all three ellipses, against the ellipses enlarged ", ellipse_wide_scale, " times:\n", sep = "")
print(outside_counts, n = Inf)
## Every species against the enlarged ellipses (as plotted positions only), for the enlarged-ellipse figure
wide_counts <- species_scores %>%
  mutate(Class = ellipse_class(cbind(NMDS1, NMDS2), wide_fits)) %>%
  count(Class, name = "As_plotted") %>%
  arrange(desc(As_plotted), Class)
write_csv(wide_counts, paste0("Derived/Excels/NMDS/nmds_ellipse_counts_x", ellipse_wide_scale, "_", model_tag, ".csv"))
cat("\nAll species against the ellipses enlarged ", ellipse_wide_scale, " times:\n", sep = "")
print(wide_counts, n = Inf)

# Candidate species for photos -----------------------------------------------
# Ranks species by draw-to-draw position stability (lower combined SD = more consistent across
# the K draws - see species_score_spread above) within whichever Habitat's average ellipse
# center (mean_ellipse_fit$center, just computed) they sit closest to - a proxy for "near the
# middle of that habitat's ellipse" without needing to eyeball the plot. Restricted to species
# with at least candidate_min_sites occupied sites so rare/noisy species don't crowd out good
# candidates.
candidate_min_sites <- 20
habitat_centers <- mean_ellipse_fit %>%
  select(Habitat, center) %>%
  mutate(cx = map_dbl(center, 1), cy = map_dbl(center, 2))

species_candidates <- species_scores %>%
  left_join(species_score_spread, by = "Species") %>%
  mutate(mean_sites_occupied = species_site_counts[match(Species, sp_names)]) %>%
  filter(mean_sites_occupied >= candidate_min_sites) %>%
  cross_join(habitat_centers) %>%
  mutate(dist_to_center = sqrt((NMDS1 - cx)^2 + (NMDS2 - cy)^2)) %>%
  slice_min(dist_to_center, by = Species, n = 1) %>%
  mutate(position_sd = sqrt(NMDS1_sd^2 + NMDS2_sd^2)) %>%
  select(Habitat, Species, mean_sites_occupied, position_sd, dist_to_center) %>%
  arrange(Habitat, position_sd)

cat(
  "\nCandidate species for photos - most stable position (lowest combined SD), nearest Habitat,",
  "min", candidate_min_sites, "sites occupied, top 5 per Habitat:\n"
)
species_candidates %>%
  slice_head(n = 5, by = Habitat) %>%
  print(n = Inf)

# Plot ------------------------------------------------------------------
# Layer order (each drawn on top of the last): faint site points, thin per-draw ellipses,
# bold mean ellipse, species labels on top of everything.
#
# Re-seeded here (same seed as the top of the script) because geom_text_repel's label layout
# draws its own random starting positions at render time - without re-seeding immediately before
# the plot is built, the labels' final arrangement (not the underlying species/site coordinates,
# which are already fixed by the cached NMDS fit) could still vary slightly run to run depending
# on how much of the seeded random stream earlier steps consumed (e.g. whether the NMDS cache was
# hit or refit).
set.seed(seed)

nmds_plot <- ggplot() +
  geom_point(
    data = mean_site_scores,
    aes(x = NMDS1, y = NMDS2, color = Habitat),
    alpha = 0.25, size = 1, show.legend = FALSE
  ) +
  geom_path(
    data = draw_ellipses,
    aes(x, y, group = Group, color = Habitat),
    alpha = 0.1, linewidth = 0.4
  ) +
  geom_path(
    data = mean_ellipses,
    aes(x, y, color = Habitat),
    linewidth = 1.4
  ) +
  # Anchored to the panel (data coords, x/y = -Inf/Inf), not the whole device like plot.tag was -
  # sits just inside the top-left corner of the panel (above it, it was cut off by the trim of the saved file).
  # Tracks nmds_draws (already filtered above if exclude_bad_draws is TRUE), so this always
  # reflects however many draws actually made it into the plot/calcs.
  annotate(
    "text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.5, size = 14 / .pt,
    label = sprintf("N = %d posterior draws", length(nmds_draws))
  ) +
  (if (show_species_points) {
    list(
      geom_point(data = filter(species_scores, !Species %in% species_photos$Species), aes(x = NMDS1, y = NMDS2), color = "black", alpha = 0.6, size = 2.4, shape = 4, stroke = 0.8),
      geom_point(data = species_photos, aes(x = NMDS1, y = NMDS2), color = "black", size = 3.6, shape = 4, stroke = 1.4)
    )
  }) +
  (if (show_species_labels) {
    geom_text_repel(
      data = species_scores_plot,
      aes(x = NMDS1, y = NMDS2, label = Species_label),
      size = 2.2, color = "grey20", max.overlaps = Inf, segment.size = 0.2
    )
  }) +
  geom_segment(
    data = species_photos,
    aes(x = NMDS1, y = NMDS2, xend = x_img, yend = y_img),
    color = "grey40", linewidth = 0.3
  ) +
  geom_image(
    data = species_photos,
    aes(x = x_img, y = y_img, image = path, size = I(photo_size))
  ) +
  geom_label(
    data = species_photos,
    aes(x = x_img, y = y_label, label = Species_label),
    size = 2.6, color = "grey20", fontface = "italic",
    fill = "white", label.size = 0, label.padding = unit(0.15, "lines")
  ) +
  scale_color_manual(values = habitat_colors, breaks = names(habitat_colors)) +
  # clip = "off" lets photos/labels spill into the plot margins rather than being cut off at the
  # panel edge - paired with the wider plot.margin below, which gives them literal canvas space
  # to render into
  coord_cartesian(xlim = plot_xlim, ylim = plot_ylim, clip = "off") +
  theme_bw() +
  theme(
    plot.margin = margin(t = 60, r = 60, b = 60, l = 60),
    axis.title = element_text(size = 16),
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 14),
    plot.caption = element_text(size = 14)
  ) +
  labs(
    x = "NMDS1", y = "NMDS2", color = "Habitat",
    # bottom-right by default (plot.caption's default hjust = 1) - a quick on-figure reference
    # for the stress value alongside the fuller diagnostic title above
    caption = sprintf("Average stress = %.3f", mean(draw_stress))
  )

# Not auto-printed here on purpose - printing a geom_image() plot to an interactive graphics
# device (e.g. RStudio's Plots pane) before that pane has a real, non-zero size throws "Error in
# grid.Call(C_convert, ...): Viewport has zero dimension(s)". ggsave() below is unaffected (it
# renders to its own device with explicit width/height), and the saved PNG is the actual output,
# so there's nothing lost by skipping the on-screen preview. Run `nmds_plot` yourself afterward,
# once your Plots pane is sized, if you want to see it inline.

# Export ------------------------------------------------------------------
# Larger canvas than the panel itself needs, so the margin-space photos (see coord_cartesian()
# above) have somewhere to actually land on the saved file instead of running off its edge.
# Filename tracks show_species_labels so the cluttered and clean versions don't overwrite each other.
# 16:9 aspect (widescreen PowerPoint slide) rather than the previous ~16:13 - wider canvas at the
# same height, so the figure fills more of the slide instead of leaving side margins once placed.
# The 20x11.25 canvas is sized generously so margin-space photos never get cut off, which
# leaves wasted white space wherever the actual content doesn't reach that far - trim it off the
# saved file directly rather than hand-tuning width/height to match the content's real extent.
# The trim leaves the y-axis title against the left edge, so a white strip as wide as the space below the x-axis title is added back there
save_trimmed <- function(plot, file, left_pad_px = 90) {
  ggsave(file, plot, bg = "white", width = 20, height = 11.25)
  trimmed <- magick::image_trim(magick::image_read(file), fuzz = 2)
  magick::image_append(c(magick::image_blank(left_pad_px, magick::image_info(trimmed)$height, "white"), trimmed)) %>%
    magick::image_write(file)
}
output_file <- paste0("Figures/NMDS_meta/nmds_habitat_", model_tag, "_posterior", if (show_species_labels) "" else "_no_text", ".png")
save_trimmed(nmds_plot, output_file)

# Enlarged-ellipse figure ----------------------------------------------------
# Supplementary view of the same ordination with every ellipse enlarged ellipse_wide_scale times (2 = 2 SD): thin per-draw and bold mean enlarged ellipses, the 1-SD mean ellipses dashed for comparison, every species as an unlabelled cross
wide_draw_ellipses <- map(draw_ellipse_fit, \(g) { g$scale <- g$scale * ellipse_wide_scale; g }) %>%
  ellipse_polygon() %>%
  mutate(Habitat = str_split_i(Group, "_", 1))
wide_mean_ellipses <- ellipse_polygon(wide_fits) %>% rename(Habitat = Group)

nmds_wide_plot <- ggplot() +
  geom_point(data = mean_site_scores, aes(x = NMDS1, y = NMDS2, color = Habitat), alpha = 0.25, size = 1, show.legend = FALSE) +
  geom_path(data = wide_draw_ellipses, aes(x, y, group = Group, color = Habitat), alpha = 0.1, linewidth = 0.4) +
  geom_path(data = mean_ellipses, aes(x, y, color = Habitat), linewidth = 0.7, linetype = "dashed") +
  geom_path(data = wide_mean_ellipses, aes(x, y, color = Habitat), linewidth = 1.4) +
  geom_point(data = species_scores, aes(x = NMDS1, y = NMDS2), color = "black", alpha = 0.7, size = 2.4, shape = 4, stroke = 0.8) +
  scale_color_manual(values = habitat_colors, breaks = names(habitat_colors)) +
  theme_bw() +
  theme(axis.title = element_text(size = 16), axis.text = element_text(size = 12), legend.title = element_text(size = 16), legend.text = element_text(size = 14)) +
  labs(x = "NMDS1", y = "NMDS2", color = "Habitat")

save_trimmed(nmds_wide_plot, paste0("Figures/NMDS_meta/nmds_habitat_", model_tag, "_posterior_x", ellipse_wide_scale, "sd.png"))
