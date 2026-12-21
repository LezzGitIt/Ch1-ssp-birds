## PhD birds in silvopastoral landscapes ##
# Post-hoc functional traits model 

## Objective: Understand if response to silvopasture is influenced by species' morphological and life-history functional traits
# Trait models (user, 2026-12-15): each trait alone (single-trait models, the main descriptive result) and one joint model of morphology, life history and specialization (which traits carry signal of their own with the others held fixed); coefficients are associations, not effects; Pagel's lambda of both kinds of models' residuals checks for phylogenetic structure the models leave out (species are treated as independent)

# Load libraries & data ---------------------------------------------------
library(tidyverse)
library(posterior)
library(spOccupancy)
library(ggdist)
ggplot2::theme_set(cowplot::theme_cowplot())
# postHocLM samples its posterior, so a fixed seed keeps the saved summary reproducible
set.seed(20261105)

## Ch1 trait table built in the sibling Fd-pd repo (01_Ch1_traits.R): the deposit traits plus eye size, BirdLife clutch, nest and incubation traits, and Forest_specialization (1/rank-weighted wooded share of BIRDBASE habitat ranks, which replaced the AVONET-based Forest_bin)
Ft <- read_csv("../Fd-pd/Derived/Functional_traits_ch1.csv")

# Occupancy model output
## Species set: "97" (species detected on at least 19 visits) or "271" (all species, range-clipped); its inputs and fit name come from current_fits (spOcc_fns.R)
Species_set <- "271"
source("Scripts/spOcc_fns.R")
# Fit whose species habitat effects are regressed on traits: "add_split_f2_inits" = the DAG base model on the corrected land cover (Multi_spp_100 row 145), with silvopasture split into live fence and dispersed trees; "add_split_year_f2_inits" = the same plus habitat by time, whose habitat effects are at the mean survey date (the only 271-species fit so far, Meta_gradient row 87)
Fit_tag <- "add_split_year_f2_inits"
## Where the multi-GB fit is not on this machine (e.g. fitted on the remote), the species' contrast draws and detection counts an earlier run of this script saved (Trait attenuation section) stand in for it
Fit_name <- paste0("Occ_mod_", Species_set, "spp_", Fit_tag, current_fits[[Species_set]]$fit_suffix, "_\\d{4}-\\d{2}-\\d{2}")
Fit_local <- length(list.files("Derived/Rdata/Model_output/Temporal", pattern = paste0("^", Fit_name, "\\.rds$"))) == 1
if (Fit_local) {
  Occ_mod_path <- find_fit(Species_set, paste0(Fit_tag, current_fits[[Species_set]]$fit_suffix))
  Occ_mod <- readRDS(Occ_mod_path)
} else {
  Saved_draws_path <- list.files("Derived/Rdata/postHoc_traits", pattern = paste0("^contrast_draws_", Fit_name, "\\.rds$"), full.names = TRUE)
  if (length(Saved_draws_path) != 1) stop("Neither the fit nor its saved contrast draws are on this machine: ", Fit_name)
  # Outputs are still named after the fit
  Occ_mod_path <- sub("^contrast_draws_", "", basename(Saved_draws_path))
  Saved_draws <- readRDS(Saved_draws_path)
}
# Stacked list the model's data were built from, for the distance-to-forest scaling and forest's reference depth
msOcc_l_path <- paste0("Derived/Rdata/Model_input/Stacked/msOcc_l_meta_", Species_set, "_", current_fits[[Species_set]]$data_tag, ".rds")

# Contrasts ---------------------------------------------------------------
# Species' habitat effects regressed on traits: each silvopasture type (live fence, dispersed trees) vs pasture and vs forest, each on the logit scale within each draw (user, 2026-11-28: the two types separately)
## Habitat term of the fit: "Habitat_split" (silvopasture split into live fence and dispersed trees) or "Habitat" (silvopasture as one habitat; the combined-habitat fit for the report's trait figure, user 2026-12-19), and the silvopasture levels it compares, named by their contrast prefix
Habitat_var <- "Habitat_split"
Ssp_levels <- list(Habitat_split = c(Lf = "Live_fence", Dt = "Dispersed_trees"), Habitat = c(Ssp = "Ssp"))[[Habitat_var]]
contrasts <- c(paste0(names(Ssp_levels), "_vs_pasture"), paste0(names(Ssp_levels), "_vs_forest"))
Contrast_labels <- list(Habitat_split = posthoc_contrast_labels, Habitat = posthoc_contrast_labels_ssp)[[Habitat_var]]
### Habitats compared at a distance to the forest edge each one's data support, as in the marginal-effects figures and the report: pasture and silvopasture at a shared distance outside forest, forest at its median depth inside forest
# A silvopasture type vs pasture is that type's Habitat_split coefficient minus pasture's, as the open habitats share the reference distance and distance enters additively; a type vs forest is (its coefficient + Dist_open slope x reference distance) minus (forest's coefficient + Dist_inside slope x reference depth), since the raw coefficient difference compares them at the forest edge, where no pasture point lies; the reference habitat's coefficient is 0, so the same contrasts come from a fit with pasture or forest as the reference (Meta_gradient rows 88 and 91)
Ref_open_m <- 100
# Trait attenuation: refit the trait models on nested species subsets, keeping species with at least each number of point-count visits with a detection (1 = every species), for every distinct subset down to the minimum number of species, for these contrasts
run_attenuation <- TRUE
Attenuation_min_species <- 46
# Cutoffs run before the full grid, which run first so their seeded draws are unchanged and label the x-axis (19, 10, 5, 2, 1, 50, 33, 25 visits = 97, 120, 158, 217, 271, 46, 66, 81 species on the 271-species fit)
Attenuation_labeled_cutoffs <- c(19, 10, 5, 2, 1, 50, 33, 25)
## Phylogenetic signal in the trait models' residuals: the BirdTree tree pruned to the observed species (written by the wrangling repo's Phylogeny_fig.R) and the taxonomy table that maps the fits' species names to its tips
run_phylo_signal <- TRUE
Tree_path <- "../Ssp-bird-data-wrangling/Derived/Single_tree.tre"
Taxonomy_path <- "../Ssp-bird-data-wrangling/Derived/Excels/Taxonomy/Taxonomy.csv"
## Phylogenetic trait regression (user, 2026-12-15): the trait models with Pagel's-lambda-correlated residuals, keeping postHocLM's per-draw logic (each occupancy draw is one imputation of the species' contrasts). Lambda cannot be estimated within a draw (the occupancy model imputes poorly detected species from a community distribution without phylogeny, which biases it toward 0), so each draw's fit fixes lambda at one parametric-bootstrap estimate from the well-detected species' posterior means (on the MCC tree) and uses one of BirdTree's 1,000 trees, integrating over posterior, lambda and tree uncertainty; lambda = 0 (independent residuals) is the bridge to postHocLM
run_phylo_regression <- TRUE
Trees_path <- "../Ssp-bird-data-wrangling/Derived/BirdTree_1000_trees.tre"
Mcc_tree_path <- "../Ssp-bird-data-wrangling/Derived/MCC_tree.tre"
Lambda_min_detections <- 19
## Species set the phylogenetic regression runs on (user, 2026-12-16: the primary trait result): the well-detected species (at least this many visits with a detection; the attenuation plots show the trait coefficients leveling off at ~80-100 species, the shrinkage artifact fading), traits restandardized within the set so a coefficient is per SD among these species (the attenuation section keeps the full-set standardization instead, so its subsets share one scale); a subset's outputs carry a _min<cutoff> suffix; add 1 to also run all species
Phylo_min_detections <- 19
Phylo_seed <- 20261107
## Forest-point silvopasture slopes (last section, ported from Fd-pd's 04_Trait_posthoc.R on 2026-12-06): do traits explain how occupancy at forest points responds to silvopasture cover in the surrounding 50-300 m ring? The response is each species' Ssp_cw_ring slope draws from the forest-only fit of all species detected at forest points (the forest-point section of spOccupancy_temporal.R), regressed on forest-relevant traits in one model (user, 2026-12-15: its own traits, not the trait-group models above)
run_forest_traits <- TRUE
### Fit pinned by name, named by its group: all 243 species detected at least once at forest points, landscape canopy at 1.5 km (full-length fit from the forest-point section of spOccupancy_temporal.R, 2026-12-15; replaced the 134-species short fit made in the Fd-pd repo, at least 5 detections)
Forest_fit_path <- c(Forest_all = "Derived/Rdata/Model_output/Temporal/Forest_groups/Occ_mod_243spp_Forest_all_forest_f1_ring_pr_phi66_ch50_lstart_2026-12-15.rds")
Forest_response_term <- "Ssp_cw_ring"
### Traits (user, 2026-12-03): forest specialization stays a trait, since group membership is set by detections, not by it
Forest_traits <- c("Forest_specialization", "Sensitivity", "Edge_share", "Dense", "Elev_range", "Log_mass", "HWI", "Fruit_nectar", "Migrant")
Forest_binary_traits <- c("Dense", "Migrant")
Forest_term_labels <- c(Forest_specialization = "Forest specialization (BIRDBASE)", Sensitivity = "Sensitivity to disturbance (Parker et al.)", Edge_share = "Share of habitats that are edge (Parker et al.)",
                 Dense = "Dense habitat (AVONET)", Elev_range = "Elevation range", Log_mass = "Body mass (log)", HWI = "Hand-wing index", Fruit_nectar = "Fruit + nectar share of diet", Migrant = "Migrant (AVONET)")
Forest_seed <- 20261203
Forest_n_chains <- 3
### Attenuation cutoffs by forest-point visits with a detection (the attenuation runs when run_attenuation is TRUE)
Forest_attenuation_min_species <- 30
Forest_attenuation_labeled_cutoffs <- c(5, 10, 15, 19, 25)
### Traits from the Fd-pd repo (01_Ch1_traits.R; 01b_Service_guilds.R for the diet shares)
Forest_traits_path <- "../Fd-pd/Derived/Functional_traits_ch1.csv"
Forest_guilds_path <- "../Fd-pd/Derived/Service_guilds.csv"

# Functions ----
## Model structure from a trait model's name: the hypothesis-group models are named Joint_<group>, the single-trait models by their trait
model_structure <- function(model_name) if_else(str_starts(model_name, "Joint_"), "Joint", "Single")

## Cutoffs for the trait attenuation: every cutoff giving a distinct species set (a cutoff between two observed detection counts repeats the next one's set) of at least min_species species, the labeled cutoffs first so their seeded draws do not depend on the rest of the grid; n_detect = named vector of each species' visits with a detection
attenuation_cutoffs <- function(n_detect, labeled_cutoffs, min_species) {
  cutoffs <- c(labeled_cutoffs, sort(unique(n_detect)))
  n_species <- map_int(cutoffs, \(cutoff) sum(n_detect >= cutoff))
  cutoffs[!duplicated(n_species) & n_species >= min_species]
}

## Posterior draws (draws x species) of one occupancy coefficient per species, and each species' number of within-season replicate visits with a detection in the fit's data (forest points only), read from the fit once and cached, since the fits are ~1.4 GB
species_slope_draws <- function(fit_path, term, cache_path) {
  if (file.exists(cache_path)) return(readRDS(cache_path))
  fit <- readRDS(fit_path)
  cols <- grep(paste0("^", term, "-"), colnames(fit$beta.samples), value = TRUE)
  stopifnot(length(cols) > 0)
  draws <- as.matrix(fit$beta.samples[, cols])
  colnames(draws) <- str_remove(cols, paste0("^", term, "-"))
  n_det <- apply(fit$y, 1, sum, na.rm = TRUE)
  stopifnot(identical(names(n_det), colnames(draws)))
  out <- list(draws = draws, n_detect_visits = n_det)
  dir.create(dirname(cache_path), showWarnings = FALSE, recursive = TRUE)
  saveRDS(out, cache_path)
  out
}

## Candidate traits for a set of species (names as in the fits, with underscores), on their natural scales: Parker et al. (1996) sensitivity to disturbance (L, M, H = 1-3) and share of habitats that are edge, AVONET habitat density (Dense = 1) and migration (Migrant = 1 unless sedentary), BIRDBASE forest specialization, elevation range, log body mass, hand-wing index, and the AVONICHE fruit + nectar share of the diet
species_traits <- function(species, traits_path, guilds_path) {
  traits <- read_csv(traits_path, show_col_types = FALSE)
  shares <- read_csv(guilds_path, show_col_types = FALSE) %>% select(Species_ayerbe, Fr, Ne)
  tibble(Species = species, Species_ayerbe = str_replace_all(species, "_", " ")) %>%
    left_join(traits, by = "Species_ayerbe") %>%
    left_join(shares, by = "Species_ayerbe") %>%
    mutate(Sensitivity = match(Parker_sensitivity, c("L", "M", "H")),
           Dense = as.numeric(Habitat.Density == "Dense"),
           Migrant = as.numeric(Migration_avo != "Sedentary"),
           Log_mass = log(Mass),
           HWI = `Hand-Wing.Index`,
           Fruit_nectar = Fr + Ne) %>%
    select(Species, Forest_specialization, Sensitivity, Edge_share, Dense, Elev_range, Log_mass, HWI, Fruit_nectar, Migrant)
}

## postHocLM of the slope draws on the chosen traits; continuous traits are standardized across these species, so each coefficient is the change in slope (logit scale) per SD of the trait, or between the two levels of a binary trait
fit_trait_posthoc <- function(draws, traits, trait_vars, binary_vars, seed, n_chains) {
  stopifnot(identical(traits$Species, colnames(draws)))
  covs <- traits %>%
    select(all_of(trait_vars)) %>%
    mutate(across(!any_of(binary_vars), \(x) as.numeric(scale(x))))
  missing <- colSums(is.na(covs))
  if (any(missing > 0)) stop("Traits missing for some species: ", paste(names(missing)[missing > 0], missing[missing > 0], collapse = ", "))
  set.seed(seed)
  postHocLM(as.formula(paste("~", paste(trait_vars, collapse = " + "))), data = list(y = draws, covs = as.data.frame(covs)), n.chains = n_chains, verbose = FALSE)
}

## Coefficient table: posterior mean, 95% CrI and P(coefficient > 0) of every term, with Bayesian R2 and Rhat; fixed column order and rounding so reruns diff cleanly
summarize_trait_posthoc <- function(fit, group, n_species) {
  beta <- fit$beta.samples
  tibble(Group = group, N_species = n_species, Term = colnames(beta),
         Mean = colMeans(beta), Lower = apply(beta, 2, quantile, 0.025), Upper = apply(beta, 2, quantile, 0.975),
         P_positive = colMeans(beta > 0), Rhat = unname(fit$rhat$beta),
         R2_median = median(fit$bayes.R2), R2_lower = quantile(fit$bayes.R2, 0.025), R2_upper = quantile(fit$bayes.R2, 0.975)) %>%
    mutate(across(where(is.double), \(x) round(x, 3)))
}

## Coefficient plot: posterior mean and 95% CrI of each trait coefficient, filled where the CrI excludes 0
plot_trait_posthoc <- function(summary_tbl, term_labels) {
  summary_tbl %>%
    filter(Term != "(Intercept)") %>%
    mutate(Trait = fct_rev(factor(term_labels[Term], levels = term_labels[term_labels %in% term_labels[Term]])),
           Excludes_zero = factor(if_else(Lower > 0 | Upper < 0, "95% CrI excludes 0", "95% CrI includes 0"), levels = c("95% CrI excludes 0", "95% CrI includes 0"))) %>%
    ggplot(aes(x = Mean, y = Trait)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.4) +
    geom_linerange(aes(xmin = Lower, xmax = Upper), linewidth = 0.6, color = "grey20") +
    geom_point(aes(fill = Excludes_zero), shape = 21, size = 2.6, color = "grey20", stroke = 0.6, show.legend = TRUE) +
    scale_fill_manual(values = c("95% CrI excludes 0" = "grey20", "95% CrI includes 0" = "white"), drop = FALSE) +
    labs(x = "Change in silvopasture slope (logit)", y = NULL, fill = NULL) +
    theme(legend.position = "bottom", legend.justification = "center", plot.margin = margin(5.5, 15, 5.5, 5.5))
}

## Coefficient plot of the single-trait and joint trait models: posterior mean and 95% CrI of every non-intercept coefficient, one column per contrast, the two model structures side by side in each trait's row, points filled where the CrI excludes zero
plot_single_joint <- function(posthoc_summary, contrast_labels = posthoc_contrast_labels, term_labels = posthoc_term_labels) {
  structure_colors <- c("Single-trait model" = "#2166ac", "Joint model" = "#b2182b")
  posthoc_summary %>%
    filter(Term != "(Intercept)") %>%
    mutate(Contrast = factor(contrast_labels[Contrast], levels = contrast_labels),
           Label = coalesce(term_labels[Term], Term),
           Trait = fct_rev(factor(Label, levels = unique(Label))),
           Structure = factor(Structure, levels = c("Single", "Joint"), labels = names(structure_colors)),
           Fill = replace(Structure, Lower <= 0 & Upper >= 0, NA)) %>%
    ggplot(aes(x = Mean, y = Trait, color = Structure)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    geom_linerange(aes(xmin = Lower, xmax = Upper), position = position_dodge(width = 0.6, orientation = "y")) +
    geom_point(aes(fill = Fill), shape = 21, size = 1.6, position = position_dodge(width = 0.6, orientation = "y")) +
    scale_color_manual(values = structure_colors) +
    scale_fill_manual(values = structure_colors, na.value = "white", guide = "none") +
    facet_wrap(~ Contrast, nrow = 1) +
    labs(x = "Trait coefficient (logit-scale habitat contrast per SD of the trait, or vs. the reference level)", y = NULL, color = NULL) +
    theme(legend.position = "bottom", strip.text = element_text(size = 9), axis.text = element_text(size = 8))
}

## The BirdTree tree (or each tree of a multi-tree file) pruned to a set of species and relabeled with their names in the fits (Genus_species, the taxonomy table's Species_ayerbe), via the taxonomy table's BirdTree names (Species_bt); stops if a species maps to no tip or two species share one
birdtree_for_species <- function(species, tree_path, taxonomy_path) {
  trees <- ape::read.tree(tree_path)
  # A file of several trees (multiPhylo) is pruned and relabeled tree by tree; all share one tip set
  first_tree <- if (inherits(trees, "multiPhylo")) trees[[1]] else trees
  tips <- read_csv(taxonomy_path, show_col_types = FALSE) %>%
    distinct(Species_ayerbe, Species_bt) %>%
    mutate(Species = str_replace(Species_ayerbe, " ", "_"), Tip = str_replace(Species_bt, " ", "_")) %>%
    filter(Species %in% species, Tip %in% first_tree$tip.label) %>%
    distinct(Species, Tip)
  if (!setequal(tips$Species, species) || anyDuplicated(tips$Species) || anyDuplicated(tips$Tip)) stop("Species without exactly one BirdTree tip of their own: ", paste(c(setdiff(species, tips$Species), tips$Species[duplicated(tips$Species) | duplicated(tips$Tip)]), collapse = ", "))
  relabel <- \(tree) { tree <- ape::keep.tip(tree, tips$Tip); tree$tip.label <- tips$Species[match(tree$tip.label, tips$Tip)]; tree }
  if (inherits(trees, "multiPhylo")) structure(map(trees, relabel), class = "multiPhylo") else relabel(trees)
}

## Pagel's lambda of one value per species (named Genus_species) on the tree pruned to those species, with the likelihood-ratio test against lambda = 0 (no phylogenetic signal)
pagel_lambda <- function(x, tree) {
  tree <- ape::keep.tip(tree, names(x))
  ps <- phytools::phylosig(tree, x[tree$tip.label], method = "lambda", test = TRUE)
  tibble(N_species = length(x), Lambda = ps$lambda, LogL = ps$logL, LogL0 = ps$logL0, P_value = ps$P)
}

## Pagel's lambda of a trait model's residuals, estimated from one value per species (named Genus_species, the rows of covs) on the tree pruned to those species, with its parametric-bootstrap distribution (data simulated from the fitted model and refit n_boot times)
lambda_bootstrap <- function(y, covs, formula, tree, n_boot) {
  dat <- covs %>% mutate(y = y)
  fit <- phylolm::phylolm(update(formula, y ~ .), data = dat, phy = ape::keep.tip(tree, rownames(covs)), model = "lambda", boot = n_boot, save = TRUE)
  list(lambda = fit$optpar, boot = unname(fit$bootstrap[, "lambda"]))
}

## One occupancy draw's trait regression with residuals correlated by Pagel's lambda on one tree already pruned to the species (lambda = 0 gives independent residuals, i.e. least squares), returning one coefficient vector drawn from the fit's sampling distribution, so that pooling the draws carries both the regression's and the occupancy posterior's uncertainty (Rubin's rule, as postHocLM's per-draw fits do)
phylo_draw_coefs <- function(y, covs, formula, tree, lambda) {
  dat <- covs %>% mutate(y = y)
  tree_lambda <- phylolm::transf.branch.lengths(tree, model = "lambda", parameters = list(lambda = lambda))$tree
  fit <- phylolm::phylolm(update(formula, y ~ .), data = dat, phy = tree_lambda, model = "BM")
  MASS::mvrnorm(1, coef(fit), vcov(fit))
}

# Format ------------------------------------------------------------------
# Reference distances on the hinge terms' scale (metres divided by the distance-to-forest SD, without centring)
occ_covs <- readRDS(msOcc_l_path)$occ.covs
Dist_scaling <- read_csv(str_replace(msOcc_l_path, "\\.rds$", "_scaling.csv"), show_col_types = FALSE) %>% filter(Process == "occupancy", Covariate == "Dist_forest")
Ref_depth_m <- forest_reference_depth(occ_covs$Dist_forest * Dist_scaling$SD + Dist_scaling$Mean, occ_covs$Habitat == "Bosque", occ_covs$Id_survey, occ_covs$Year_grp)
d_open <- Ref_open_m / Dist_scaling$SD
d_in <- Ref_depth_m / Dist_scaling$SD
if (Fit_local) {
  # Rows correspond to the posterior MCMC samples and the columns correspond to species
  beta_draws <- as.data.frame(as.matrix(Occ_mod$beta.samples))
  species_draws <- function(term) beta_draws %>% select(starts_with(paste0(term, "-"))) %>% rename_with(~str_remove(., paste0(term, "-")))
  # A habitat's coefficient draws, 0 for the fit's reference habitat
  habitat_draws <- function(level) if (any(startsWith(names(beta_draws), paste0(Habitat_var, level, "-")))) species_draws(paste0(Habitat_var, level)) else 0
  pasture_draws <- habitat_draws("Pastizales")
  forest_draws <- habitat_draws("Bosque") + species_draws("Dist_inside") * d_in
  y_draws_l <- c(
    map(Ssp_levels, \(l) habitat_draws(l) - pasture_draws) |> set_names(paste0(names(Ssp_levels), "_vs_pasture")),
    map(Ssp_levels, \(l) habitat_draws(l) + species_draws("Dist_open") * d_open - forest_draws) |> set_names(paste0(names(Ssp_levels), "_vs_forest"))
  )
} else {
  y_draws_l <- Saved_draws$contrast_draws
}
y_draws_l <- y_draws_l[contrasts]
# Species order (and the threatened-species section) from the mean of the silvopasture levels' effects vs pasture
y_draws <- reduce(y_draws_l[paste0(names(Ssp_levels), "_vs_pasture")], `+`) / length(Ssp_levels)

# >PCA --------------------------------------------------------------------
# PCA of bill morph
pca_bill <- prcomp(data = Ft, ~ Beak.Depth + Beak.Length_Nares + Beak.Width)
Ft$Beak_size <- pca_bill$x[,1]
Ft$Beak_shape <- pca_bill$x[,2]
biplot(pca_bill)

## If beak size axes are negative, make positive
if(all(pca_bill$rotation[,1] < 0)){
  Ft$Beak_size <- -Ft$Beak_size
} else if(all(pca_bill$rotation[,1] > 0)){
  Ft$Beak_size
} else{
  stop("Inconsistent axes directionality")
}

# PCA of body size
pca_size <- prcomp(data = Ft, ~ Mass + Tail.Length + Tarsus.Length)
Ft$Body_size <- pca_size$x[,1]
# Dominated by mass
biplot(pca_size)

## If body size axes are negative, make positive
if(all(pca_size$rotation[,1] < 0)){
  Ft$Body_size <- -Ft$Body_size
} else if(all(pca_size$rotation[,1] > 0)){
  Ft$Body_size
} else{
  stop("Inconsistent axes directionality")
}

# >General ----------------------------------------------------------------
## Foraging stratum (user, 2026-12-16): EltonTraits (Wilman et al. 2014) foraging-strata percentages averaged on a scale from 0 (ground) to 1 (canopy), as in Ausprey et al. (2021): ground and water 0, understory 1/3, mid-high 2/3, canopy 1. Aerial foraging is dropped and the rest renormalized, so a sally or hover counts at the stratum the bird forages from; species Parker et al. (1996) code as aerial only (swifts, swallows) get NA; species that take aquatic prey mostly by plunging (AVONICHE perch-plunge, plunge and air-plunge niches APP + APL + APA >= 50%: kingfishers, osprey) are scored from their Parker strata instead (T 0, U 1/3, M 2/3, C 1, averaged; NA when Parker lists none of these), as their EltonTraits strata are almost all water
# Sources are named here rather than at the top because Prior_sensitivity.R evaluates this section on its own
Elton_path <- "../../../Datasets_external/Jetz_Eltonian_Traits/Jetz_BirdFuncDat_Eltonian.txt"
Avoniche_path <- "../../../Datasets_external/AVONICHE/Avoniche1_Birdlife2020.csv"
Stratum_taxonomy_path <- "../Ssp-bird-data-wrangling/DataS1/Taxonomy.csv"
Stratum_weights <- c(T = 0, U = 1/3, M = 2/3, C = 1)
Elton_strata <- read_tsv(Elton_path, show_col_types = FALSE) %>%
  select(Species_bt = Scientific, Water_below = `ForStrat-watbelowsurf`, Water_around = `ForStrat-wataroundsurf`, Ground = `ForStrat-ground`, Understory = `ForStrat-understory`, Midhigh = `ForStrat-midhigh`, Canopy = `ForStrat-canopy`) %>%
  # The file's two trailing rows hold no species
  filter(!is.na(Species_bt))
Plunge_divers <- read_csv(Avoniche_path, show_col_types = FALSE) %>% rename(Species_bl = 1) %>% filter(APP + APL + APA >= 50) %>% pull(Species_bl)
Stratum_tbl <- Ft %>%
  distinct(Species_ayerbe, Species_bl, Parker_stratum) %>%
  # Three species (Piranga flava, Setophaga petechia, Turdus albicollis) map to two BirdTree taxa each; their EltonTraits scores are averaged below
  left_join(distinct(read_csv(Stratum_taxonomy_path, show_col_types = FALSE), Species_ayerbe, Species_bt), by = "Species_ayerbe", relationship = "many-to-many") %>%
  left_join(Elton_strata, by = "Species_bt", relationship = "many-to-one") %>%
  mutate(Parker_score = map_dbl(str_split(str_remove_all(Parker_stratum, "\\?"), "/"), \(codes) mean(Stratum_weights[codes], na.rm = TRUE)),
         Elton_score = (Understory / 3 + 2 * Midhigh / 3 + Canopy) / (Water_below + Water_around + Ground + Understory + Midhigh + Canopy),
         Foraging_stratum = case_when(Parker_stratum %in% "A" ~ NA, Species_bl %in% Plunge_divers ~ Parker_score, .default = Elton_score),
         Foraging_stratum = if_else(is.nan(Foraging_stratum), NA, Foraging_stratum)) %>%
  summarise(Foraging_stratum = mean(Foraging_stratum), .by = Species_ayerbe)
stopifnot(!anyDuplicated(Stratum_tbl$Species_ayerbe))
Ft <- left_join(Ft, Stratum_tbl, by = "Species_ayerbe", relationship = "many-to-one")

## General format - Ensure species line up in Ft and y_draws
Spp <- str_replace(names(y_draws), "_", " ")
Ft_spp <- Ft %>%
  filter(Species_ayerbe %in% Spp) %>%
  rename(HWI = `Hand-Wing.Index`) %>%
  mutate(Species_ayerbe = factor(Species_ayerbe, levels = Spp),
         Trophic.Level = ifelse(
           Trophic.Level == "Scavenger", "Carnivore", Trophic.Level),
         # Parker et al. (1996) sensitivity to disturbance as low vs medium or high (64 vs 33 of the 97 well-detected species; only 6 high), user 2026-12-16
         Sensitivity_mh = if_else(is.na(Parker_sensitivity), NA, Parker_sensitivity %in% c("M", "H")),
         # Number of nest site types as one vs two or more (Sheard-first count; 61 of 88 well-detected breeding species at 1), user 2026-12-16
         Nest_locs_multi = N_nest_locs_sheard >= 2
         ) %>%
  arrange(Species_ayerbe) %>%
  mutate(across(where(is.numeric), scale)) %>% 
  select(-Species_bl) %>% 
  distinct()

# >Trait models -----------------------------------------------------------
## Traits by hypothesis group (user, 2026-12-16): every trait gets a single-trait model (the main result), and each group in Joint_groups also enters one joint model, Joint_<group>, replacing the earlier single 13-trait joint model (16 coefficients on 97 species, every 95% interval spanning 0); eye size stays single-trait only
# Generation length sits with reproduction, apart from body size (Spearman 0.89 with body mass on the 97 well-detected species); migration was examined and dropped (82 resident, 6 long-distance and 9 partial migrants among the 97, the partial migrants mostly open-country birds resident in Colombia); habitat density stays in specialization for now; Parker et al.'s edge share was not added (conceptually close to habitat density); nest enclosure is the mean of a species' nest classes scored 1 (open) to 3 (enclosed), kept numeric
# Clutch_mean rather than BirdLife's Clutch_bl (more species; r = 0.85); the nest-site count is Sheard et al. 2024 first (every location across three handbooks) rather than BIRDBASE first (r = 0.78)
Trait_groups <- list(Mobility = c("Body_size", "HWI"), Resource_use = c("Diet_breadth", "Trophic.Level", "Beak_size", "Beak_shape", "Foraging_stratum"), Specialization = c("Habitat.Density", "Forest_specialization", "Habitat_breadth", "Elev_range", "Range.Size", "Sensitivity_mh"), Reproduction = c("Gen_length", "Clutch_mean", "Nest_ground_bush", "Nest_locs_multi", "Nest_exposure"), Eye_size = "Eye_resid")
Joint_groups <- c("Mobility", "Resource_use", "Specialization", "Reproduction")
# One trait model per element, named by its trait (single-trait models) or Joint_<group>
Trait_models <- c(as.list(set_names(unlist(Trait_groups, use.names = FALSE))), set_names(Trait_groups[Joint_groups], paste0("Joint_", Joint_groups)))
## Data list required by postHocLM for each model: the species with every trait of the model (postHocLM cannot accept missing covariates) and their occupancy-draw columns; each assignment is one line, as Prior_sensitivity.R re-evaluates these lines on their own
postHoc_data <- map(Trait_models, \(traits) { covs <- Ft_spp %>% select(Species_ayerbe, all_of(traits)) %>% filter(if_all(all_of(traits), \(x) !is.na(x))); list(y = y_draws[, str_replace(as.character(covs$Species_ayerbe), " ", "_")], covs = covs) })
postHoc_forms <- map(Trait_models, \(traits) reformulate(traits))

# Examine correlations ----------------------------------------------------
# Numeric traits of every group (the categorical ones enter the joint models' GVIF check)
Ft_spp %>%
  select(all_of(unlist(Trait_groups, use.names = FALSE))) %>%
  select(where(is.numeric)) %>%
  GGally::ggcorr(label = T, label_size = 2, label_round = 2, hjust = 0.75, size = 3, layout.exp = 1.01)

# Run model ---------------------------------------------------------------
# postHocLM pairs trait rows with occupancy-draw columns by position, so the species must match in the same order
iwalk(postHoc_data, \(d, nm) if (!identical(str_replace(as.character(d$covs$Species_ayerbe), " ", "_"), colnames(d$y))) stop(nm, ": trait-table species do not match the occupancy-draw columns"))

## Every trait model (the data lists and formulas of the Trait models section) for each contrast, swapping in that contrast's draws for the same species; priors from the shared functions file (Normal(0, variance 2.72) on the coefficients, inverse-gamma(1, 0.1) on the residual variance)
postHoc_fits <- map(y_draws_l, \(y_contrast) imap(postHoc_data, \(d, nm) postHocLM(formula = postHoc_forms[[nm]], data = list(y = y_contrast[, colnames(d$y)], covs = d$covs), priors = posthoc_priors)))

# Plot --------------------------------------------------------------------
## Posterior mean, 95% CrI and P(>0) of every coefficient of one trait model, with its number of species and median Bayesian R2; Trait = the trait-table column each coefficient comes from (a categorical trait gives one coefficient per non-reference level)
posthoc_fit_summary <- function(fit, covs) {
  b <- as.matrix(fit$beta.samples)
  traits <- setdiff(names(covs), "Species_ayerbe")
  trait_of <- map_chr(colnames(b), \(term) { hits <- traits[startsWith(term, traits)]; if (length(hits) == 0) NA_character_ else hits[which.max(nchar(hits))] })
  tibble(Trait = trait_of, Term = colnames(b), Mean = colMeans(b), Lower = apply(b, 2, quantile, 0.025), Upper = apply(b, 2, quantile, 0.975), P_positive = colMeans(b > 0), N_species = nrow(covs), Bayes_R2 = median(as.numeric(fit$bayes.R2)))
}

# Formatting function
format.for.plotting <- function(samples){
  samples %>% as_draws_df() %>%
    pivot_longer(cols = everything(), names_to = "param", values_to = "value") %>%
    mutate(param = as.factor(param))
}

# Plot posteriors function
plot_half_eye <- function(df, y_var, N_species = length(N_det), Intercept = FALSE){
  if(isFALSE(Intercept)) {df <-  df %>% filter(param != "(Intercept)") }
  df %>% filter(!str_detect({{ y_var }}, "^\\.")) %>% # rm .iteration, .draw, and .chain
    ggplot(aes(x = value, y = {{ y_var }}, fill = {{ y_var }})) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    stat_halfeye(alpha = .8) +
    labs(x = NULL, y = NULL, title = paste({{ N_species }}, "species")) +
    guides(fill = "none")
}

## Posterior of every coefficient of the joint models, one plot per contrast and group (the single-trait models are in the coefficient plot below)
iwalk(postHoc_fits, \(fits, contrast) iwalk(fits[str_starts(names(fits), "Joint_")], \(fit, nm) {
  print(format.for.plotting(fit$beta.samples) %>% plot_half_eye(y_var = param, N_species = nrow(postHoc_data[[nm]]$covs)) + labs(subtitle = paste(contrast, nm, sep = ": ")))
}))

# Save summary ------------------------------------------------------------
# One row per contrast x trait-model coefficient (posterior mean, 95% CrI, P(>0)) with the number of species and the median Bayesian R2; Model = the trait of a single-trait model or Joint_<group>. The file name carries the occupancy fit's name so a summary is never attributed to another fit
postHoc_summary <- imap(postHoc_fits, \(fits, contrast) imap(fits, \(fit, nm) {
  posthoc_fit_summary(fit, postHoc_data[[nm]]$covs) %>% mutate(Contrast = contrast, Model = nm, Structure = model_structure(nm), .before = 1)
}) %>% list_rbind()) %>%
  list_rbind() %>%
  mutate(across(c(Mean, Lower, Upper, P_positive, Bayes_R2), \(x) round(x, 3)))
write_csv(postHoc_summary, paste0("Derived/Excels/postHoc/postHoc_trait_models_", sub("\\.rds$", "", basename(Occ_mod_path)), ".csv"))

## Coefficient plot of the single-trait and joint models by contrast, named after the occupancy fit
dir.create("Figures/postHoc_traits", showWarnings = FALSE)
postHoc_plot <- plot_single_joint(postHoc_summary, Contrast_labels)
ggsave(paste0("Figures/postHoc_traits/postHoc_trait_models_", sub("\\.rds$", "", basename(Occ_mod_path)), ".png"), postHoc_plot, width = 13, height = 7, bg = "white")
print(postHoc_plot)

# Phylogenetic signal in trait-model residuals ----
### postHocLM treats species as independent, so shared ancestry is the main unmodeled confounder: Pagel's lambda of each species' posterior-mean residual, per contrast and trait model, with the contrast itself (no traits) as the baseline
## The single-trait models' residuals still hold the phylogenetically structured signal of every trait left out, so their CrIs are the most likely to be too narrow: if their residuals show no signal they stay the primary result, and if only the joint model's do, the joint model becomes it (user, 2026-12-15)
if (run_phylo_signal) {
  Tree <- birdtree_for_species(names(y_draws), Tree_path, Taxonomy_path)
  phylo_signal <- imap(postHoc_fits, \(fits, contrast) {
    baseline <- pagel_lambda(colMeans(y_draws_l[[contrast]]), Tree) %>% mutate(Model = "No traits", Structure = "None", .before = 1)
    resid <- imap(fits, \(fit, nm) {
      # Posterior mean over draws of each species' residual (its contrast draw minus the model's fitted value in that draw)
      stopifnot(identical(dim(fit$y.hat.samples), dim(postHoc_data[[nm]]$y)))
      x <- set_names(colMeans(as.matrix(y_draws_l[[contrast]][, colnames(postHoc_data[[nm]]$y)]) - fit$y.hat.samples), colnames(postHoc_data[[nm]]$y))
      pagel_lambda(x, Tree) %>% mutate(Model = nm, Structure = model_structure(nm), .before = 1)
    }) %>% list_rbind()
    bind_rows(baseline, resid) %>% mutate(Contrast = contrast, .before = 1)
  }) %>%
    list_rbind() %>%
    mutate(across(c(Lambda, LogL, LogL0, P_value), \(x) round(x, 3)))
  write_csv(phylo_signal, paste0("Derived/Excels/postHoc/postHoc_phylo_signal_", sub("\\.rds$", "", basename(Occ_mod_path)), ".csv"))
  # Range of lambda and number of models with P < 0.05 by structure and contrast
  phylo_signal %>%
    summarize(N_models = n(), Lambda_min = min(Lambda), Lambda_max = max(Lambda), N_P_below_0.05 = sum(P_value < 0.05), .by = c(Contrast, Structure)) %>%
    print(n = Inf)
}

# Trait attenuation by species subset ----
# Rare species' habitat effects are mostly shrunk to the community mean, so adding them should pull trait coefficients toward 0 (Jeff Doser's point); each subset's trait models are refit from the same occupancy draws, with traits kept on the full set's scale so coefficients are comparable across subsets
# Point-count visits (within-season replicates) with a detection per species, the count the species-inclusion cutoff uses (Num_detect_cutoff in 01_Wrangling_ms.R)
N_det <- if (Fit_local) apply(Occ_mod$y, 1, sum, na.rm = TRUE) else Saved_draws$n_detect_visits
## Species' contrast draws (one draws-by-species table per contrast) and detection counts, so further trait models on the same fit can run without loading the multi-GB fit
if (Fit_local) {
  dir.create("Derived/Rdata/postHoc_traits", showWarnings = FALSE)
  saveRDS(list(contrast_draws = y_draws_l, n_detect_visits = N_det), paste0("Derived/Rdata/postHoc_traits/contrast_draws_", sub("\\.rds$", "", basename(Occ_mod_path)), ".rds"))
}
if (run_attenuation) {
  cutoffs <- attenuation_cutoffs(N_det, Attenuation_labeled_cutoffs, Attenuation_min_species)
  set.seed(20261105)
  attenuation_summary <- map(cutoffs, \(cutoff) {
    keep <- names(N_det)[N_det >= cutoff]
    imap(y_draws_l, \(y_contrast, contrast) imap(postHoc_data, \(d, nm) {
      sub <- posthoc_subset_fit(y_contrast, d, postHoc_forms[[nm]], keep)
      posthoc_fit_summary(sub$fit, sub$covs) %>% mutate(Cutoff = cutoff, Species_in_set = length(keep), Contrast = contrast, Model = nm, Structure = model_structure(nm), .before = 1)
    }) %>% list_rbind()) %>% list_rbind()
  }) %>%
    list_rbind() %>%
    mutate(across(c(Mean, Lower, Upper, P_positive, Bayes_R2), \(x) round(x, 3)))
  attenuation_name <- paste0("postHoc_trait_models_attenuation_", sub("\\.rds$", "", basename(Occ_mod_path)))
  write_csv(attenuation_summary, paste0("Derived/Excels/postHoc/", attenuation_name, ".csv"))

  ## Each trait coefficient against the number of species in the subset (log axis): line = posterior mean, band = 95% CrI, one point per subset, filled where the 95% CrI excludes zero
  attenuation_long <- attenuation_summary %>%
    filter(Term != "(Intercept)") %>%
    mutate(Term_label = coalesce(posthoc_term_labels[Term], Term),
           Excludes_zero = Lower > 0 | Upper < 0,
           # Compared habitat (panel) and silvopasture type (color)
           Comparison = if_else(str_detect(Contrast, "pasture$"), "vs. pasture", "vs. forest") %>% fct_relevel("vs. pasture"),
           Series = recode(str_extract(Contrast, "^[A-Za-z]+"), Lf = "Live fences", Dt = "Dispersed trees") %>% fct_relevel("Live fences", "Dispersed trees"),
           Structure = factor(Structure, levels = c("Single", "Joint"), labels = c("Single-trait model", "Joint model")))
  # Ribbons and lines take the series color and lines the model structure's linetype; points are filled with the color only where the CrI excludes zero
  attenuation_layers <- list(
    geom_hline(yintercept = 0, linetype = "dashed"),
    geom_ribbon(aes(ymin = Lower, ymax = Upper, fill = Series, group = interaction(Series, Structure)), alpha = 0.1, color = NA),
    geom_line(aes(color = Series, linetype = Structure)),
    geom_point(aes(color = Series), shape = 21, fill = "white", size = 1, data = \(d) filter(d, !Excludes_zero)),
    geom_point(aes(color = Series, fill = Series), shape = 21, size = 1.3, data = \(d) filter(d, Excludes_zero)),
    scale_x_log10(breaks = map_int(Attenuation_labeled_cutoffs, \(cutoff) sum(N_det >= cutoff))),
    labs(x = "Species in the subset (log scale)", y = "Trait coefficient (posterior mean, 95% CrI)", color = NULL, fill = NULL, linetype = NULL),
    theme(legend.position = "bottom", strip.text = element_text(size = 9), axis.text = element_text(size = 8))
  )
  # Every coefficient, one panel per trait, the two comparisons side by side
  attenuation_plot <- ggplot(attenuation_long, aes(x = Species_in_set, y = Mean)) +
    attenuation_layers +
    facet_wrap(~ Term_label + Comparison, scales = "free_y", ncol = 6, labeller = label_wrap_gen(28, multi_line = FALSE))
  ggsave(paste0("Figures/postHoc_traits/", attenuation_name, ".png"), attenuation_plot, width = 16, height = 18, bg = "white")
  print(attenuation_plot)
  # Only the trait-by-comparison panels in which a 95% CrI excludes zero in at least one subset (for either silvopasture type), comparisons with forest first, each panel labeled with its comparison in the top-right corner
  attenuation_excl0 <- attenuation_long %>%
    filter(any(Excludes_zero), .by = c(Term, Comparison)) %>%
    arrange(desc(Comparison), Term_label) %>%
    mutate(Panel = fct_inorder(paste(Term_label, Comparison, sep = " | ")))
  attenuation_plot_excl0 <- ggplot(attenuation_excl0, aes(x = Species_in_set, y = Mean)) +
    attenuation_layers +
    geom_text(aes(x = Inf, y = Inf, label = Comparison), data = distinct(attenuation_excl0, Panel, Comparison), hjust = 1.1, vjust = 1.5, size = 3.2, fontface = "bold") +
    facet_wrap(~ Panel, scales = "free_y", ncol = 2, labeller = as_labeller(\(x) str_remove(x, " \\|.*$")))
  ggsave(paste0("Figures/postHoc_traits/", attenuation_name, "_excl0.png"), attenuation_plot_excl0, width = 9, height = 1 + 2.3 * ceiling(n_distinct(attenuation_excl0$Panel) / 2), bg = "white")
  print(attenuation_plot_excl0)
}

# Phylogenetic trait regression ----
### Every trait model and contrast refit per occupancy draw with phylogenetically correlated residuals (configuration and rationale at the top); "Independent" fixes lambda at 0 with the same procedure, the bridge to postHocLM
if (run_phylo_regression) {
  Trees <- birdtree_for_species(names(y_draws), Trees_path, Taxonomy_path)
  Mcc_tree <- birdtree_for_species(names(y_draws), Mcc_tree_path, Taxonomy_path)
  n_draws <- nrow(y_draws)
  Lambda_species <- names(N_det)[N_det >= Lambda_min_detections]
  # Once per species set, reseeded so each set's results do not depend on which sets run before it
  walk(Phylo_min_detections, \(min_det) {
    set.seed(Phylo_seed)
    set_suffix <- if (min_det > 1) paste0("_min", min_det) else ""
    set_data <- map(postHoc_data, \(d) { keep <- colnames(d$y) %in% names(N_det)[N_det >= min_det]; list(y = d$y[, keep], covs = droplevels(d$covs[keep, ]) %>% mutate(across(where(is.numeric), \(x) as.numeric(scale(x))))) })
    # One tree per draw, every tree used once before any is reused, in random order
    draw_tree <- sample(rep_len(sample(length(Trees)), n_draws))
    phylo_coefs <- imap(set_data, \(d, nm) {
      spp <- colnames(d$y)
      covs <- d$covs %>% mutate(across(where(is.matrix), as.numeric)) %>% select(-Species_ayerbe) %>% as.data.frame() %>% `rownames<-`(spp)
      trees_model <- map(Trees[draw_tree], \(tree) ape::keep.tip(tree, spp))
      well_detected <- spp %in% Lambda_species
      imap(y_draws_l, \(y_contrast, contrast) {
        y <- as.matrix(y_contrast[, spp])
        lambda <- lambda_bootstrap(colMeans(y)[well_detected], covs[well_detected, , drop = FALSE], postHoc_forms[[nm]], Mcc_tree, n_draws)
        fit_draws <- \(lambdas) map(seq_len(n_draws), \(i) phylo_draw_coefs(y[i, ], covs, postHoc_forms[[nm]], trees_model[[i]], lambdas[i])) %>% reduce(rbind)
        list(Lambda = lambda$lambda, Lambda_boot = lambda$boot, Phylogenetic = fit_draws(lambda$boot), Independent = fit_draws(rep(0, n_draws)))
      })
    })
    saveRDS(phylo_coefs, paste0("Derived/Rdata/postHoc_traits/phylo_regression_draws_", sub("\\.rds$", "", basename(Occ_mod_path)), set_suffix, ".rds"))

    ## One row per contrast x trait model x method x coefficient (mean, 95% and 90% intervals and share > 0 of the pooled draws), with lambda's estimate and bootstrap 95% interval among the well-detected species
    phylo_summary <- imap(phylo_coefs, \(by_contrast, nm) imap(by_contrast, \(res, contrast) map(c("Phylogenetic", "Independent"), \(method) {
      b <- res[[method]]
      tibble(Contrast = contrast, Model = nm, Structure = model_structure(nm), Method = method, Term = colnames(b), Mean = colMeans(b), Lower = apply(b, 2, quantile, 0.025), Upper = apply(b, 2, quantile, 0.975), Lower90 = apply(b, 2, quantile, 0.05), Upper90 = apply(b, 2, quantile, 0.95), P_positive = colMeans(b > 0), N_species = ncol(set_data[[nm]]$y), N_lambda_species = sum(colnames(set_data[[nm]]$y) %in% Lambda_species),
             Lambda = if (method == "Phylogenetic") res$Lambda else 0, Lambda_lower = if (method == "Phylogenetic") quantile(res$Lambda_boot, 0.025) else 0, Lambda_upper = if (method == "Phylogenetic") quantile(res$Lambda_boot, 0.975) else 0)
    }) %>% list_rbind()) %>% list_rbind()) %>%
      list_rbind() %>%
      mutate(across(c(Mean, Lower, Upper, Lower90, Upper90, P_positive, Lambda, Lambda_lower, Lambda_upper), \(x) round(x, 3)))
    write_csv(phylo_summary, paste0("Derived/Excels/postHoc/postHoc_phylo_regression_", sub("\\.rds$", "", basename(Occ_mod_path)), set_suffix, ".csv"))

    ## Bridge check against postHocLM refit on the same species and standardization, then lambda by contrast and structure
    posthoc_lm <- imap(y_draws_l, \(y_contrast, contrast) imap(set_data, \(d, nm) {
      sub <- posthoc_subset_fit(y_contrast, d, postHoc_forms[[nm]], colnames(d$y))
      posthoc_fit_summary(sub$fit, sub$covs) %>% mutate(Contrast = contrast, Model = nm, Structure = model_structure(nm), Method = "postHocLM", .before = 1)
    }) %>% list_rbind()) %>% list_rbind()
    bridge <- inner_join(filter(phylo_summary, Method == "Independent"), posthoc_lm, by = c("Contrast", "Model", "Term"), suffix = c("", "_lm"))
    cat("\nSpecies with >=", min_det, "visits with a detection; Independent (lambda = 0) vs postHocLM:", nrow(bridge), "coefficients; max |mean difference|", max(abs(bridge$Mean - bridge$Mean_lm)), "; median width ratio", round(median((bridge$Upper - bridge$Lower) / (bridge$Upper_lm - bridge$Lower_lm)), 3), "\n")
    phylo_summary %>%
      filter(Method == "Phylogenetic") %>%
      distinct(Contrast, Structure, Model, Lambda, Lambda_lower, Lambda_upper) %>%
      summarize(N_models = n(), Lambda_min = min(Lambda), Lambda_median = median(Lambda), Lambda_max = max(Lambda), .by = c(Contrast, Structure)) %>%
      print(n = Inf)

    ## Coefficients of the three methods side by side, one column per contrast, single-trait models above and the joint model below; points filled where the 95% interval excludes 0
    method_colors <- c("postHocLM" = "grey40", "Independent (lambda = 0)" = "#2166ac", "Phylogenetic" = "#b2182b")
    phylo_plot <- bind_rows(phylo_summary, select(posthoc_lm, Contrast, Model, Structure, Method, Term, Mean, Lower, Upper)) %>%
      filter(Term != "(Intercept)") %>%
      mutate(Method = factor(recode(Method, Independent = "Independent (lambda = 0)"), levels = names(method_colors)),
             Contrast = factor(Contrast_labels[Contrast], levels = Contrast_labels),
             Structure = factor(Structure, levels = c("Single", "Joint"), labels = c("Single-trait models", "Joint model")),
             Label = coalesce(posthoc_term_labels[Term], Term),
             Trait = fct_rev(factor(Label, levels = unique(Label))),
             Fill = replace(Method, Lower <= 0 & Upper >= 0, NA)) %>%
      ggplot(aes(x = Mean, y = Trait, color = Method)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
      geom_linerange(aes(xmin = Lower, xmax = Upper), position = position_dodge(width = 0.7, orientation = "y")) +
      geom_point(aes(fill = Fill), shape = 21, size = 1.4, position = position_dodge(width = 0.7, orientation = "y")) +
      scale_color_manual(values = method_colors) +
      scale_fill_manual(values = method_colors, na.value = "white", guide = "none") +
      facet_grid(Structure ~ Contrast, scales = "free_y", space = "free_y") +
      labs(x = "Trait coefficient (logit-scale habitat contrast per SD of the trait, or vs. the reference level)", y = NULL, color = NULL) +
      theme(legend.position = "bottom", strip.text = element_text(size = 9), axis.text = element_text(size = 7))
    ggsave(paste0("Figures/postHoc_traits/postHoc_phylo_regression_", sub("\\.rds$", "", basename(Occ_mod_path)), set_suffix, ".png"), phylo_plot, width = 13, height = 11, bg = "white")
    print(phylo_plot)
  })
}

# Inspect Threatened species ------------------------------------------------------
tibble(Species_ayerbe = str_replace(names(y_draws), "_", " "), 
       Response = colMeans(y_draws)) %>% 
  left_join(Ft[, c("Species_ayerbe", "Gen_length")]) %>%
  ggplot(aes(x = Gen_length, y = Response)) +
  geom_point() + 
  geom_smooth()

# Select T&E species
Spp_te <- Ft %>% 
  mutate(Species_ayerbe_ = str_replace(Species_ayerbe, " ", "_")) %>%
  filter(Iucn_red_list != "LC") %>% 
  filter(Species_ayerbe_ %in% names(N_det)) %>% 
  select(Species_ayerbe_, Iucn_red_list)

# Sample sizes of T&E species: the number of point-count visits with a detection (N_det, above)
N_det_te <- tibble(Species_ayerbe = Spp_te$Species_ayerbe_, N = N_det[Spp_te$Species_ayerbe_])
arrange(N_det_te, N)

# Plot of their silvopasture vs pasture effects, with each species' N to the right of the panel
y_draws %>%
  select(Spp_te$Species_ayerbe_) %>%
  pivot_longer(cols = everything(), 
               names_to = "Species_ayerbe", 
               values_to = "value") %>%
  plot_half_eye(y_var = Species_ayerbe, Intercept = NA) +
  geom_text(data = N_det_te, aes(x = Inf, y = Species_ayerbe, label = paste("N =", N)), inherit.aes = FALSE, hjust = -0.1, vjust = -0.5, size = 3.5) +
  coord_cartesian(clip = "off") +
  labs(caption = "N = point-count visits with a detection") +
  theme(plot.margin = margin(5.5, 50, 5.5, 5.5))

# Forest-point silvopasture slopes ----
if (run_forest_traits) {
  group <- names(Forest_fit_path)
  fit_name <- tools::file_path_sans_ext(basename(Forest_fit_path[[group]]))
  slopes <- species_slope_draws(Forest_fit_path[[group]], Forest_response_term, file.path("Derived/Rdata/postHoc_traits", paste0("forest_", Forest_response_term, "_draws_", fit_name, ".rds")))
  draws <- slopes$draws
  traits <- species_traits(colnames(draws), Forest_traits_path, Forest_guilds_path)
  fit <- fit_trait_posthoc(draws, traits, Forest_traits, Forest_binary_traits, Forest_seed, Forest_n_chains)
  summary_tbl <- summarize_trait_posthoc(fit, group, ncol(draws))
  write_csv(summary_tbl, file.path("Derived/Excels/postHoc", paste0("Forest_posthoc_", Forest_response_term, "_", fit_name, ".csv")))
  cat("\n", group, ":", ncol(draws), "species; Bayesian R2", summary_tbl$R2_median[1], "(", summary_tbl$R2_lower[1], "to", summary_tbl$R2_upper[1], "); max Rhat", max(summary_tbl$Rhat), "\n")
  print(select(summary_tbl, Term, Mean, Lower, Upper, P_positive), n = Inf)
  coef_plot <- plot_trait_posthoc(summary_tbl, Forest_term_labels)
  ggsave(file.path("Figures/postHoc_traits", paste0("Forest_posthoc_", Forest_response_term, "_", fit_name, ".png")), coef_plot, width = 7.5, height = 4.5, dpi = 300, bg = "white")
  print(coef_plot)

  ## Forest-point trait attenuation ----
  # Rare species' slopes are mostly shrunk to the community mean, so adding them should pull trait coefficients toward 0; each subset's model is refit from the same slope draws, with traits standardized within the subset (as in the full-set model) so a coefficient is always per SD among the species modeled
  if (run_attenuation) {
    n_det <- slopes$n_detect_visits
    cutoffs <- attenuation_cutoffs(n_det, Forest_attenuation_labeled_cutoffs, Forest_attenuation_min_species)
    attenuation_summary <- map(cutoffs, \(cutoff) {
      keep <- n_det >= cutoff
      fit_subset <- fit_trait_posthoc(draws[, keep, drop = FALSE], traits[keep, ], Forest_traits, Forest_binary_traits, Forest_seed, Forest_n_chains)
      summarize_trait_posthoc(fit_subset, group, sum(keep)) %>% mutate(Cutoff = cutoff, .after = Group)
    }) %>%
      list_rbind() %>%
      arrange(N_species, Term)
    write_csv(attenuation_summary, file.path("Derived/Excels/postHoc", paste0("Forest_posthoc_attenuation_", Forest_response_term, "_", fit_name, ".csv")))

    ## Each trait coefficient against the number of species in the subset (log axis), one panel per trait; line = posterior mean, band = 95% CrI
    attenuation_plot <- attenuation_summary %>%
      filter(Term != "(Intercept)") %>%
      mutate(Trait = factor(Forest_term_labels[Term], levels = Forest_term_labels)) %>%
      ggplot(aes(x = N_species, y = Mean, ymin = Lower, ymax = Upper)) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      geom_ribbon(alpha = 0.2, fill = "#1b7837") +
      geom_line(color = "#1b7837") +
      scale_x_log10(breaks = c(min(attenuation_summary$N_species), map_int(Forest_attenuation_labeled_cutoffs, \(cutoff) sum(n_det >= cutoff)))) +
      facet_wrap(~ Trait, scales = "free_y", labeller = label_wrap_gen(30)) +
      labs(x = "Species in the subset (log scale)", y = "Trait coefficient (posterior mean, 95% CrI)") +
      theme(strip.text = element_text(size = 9), axis.text = element_text(size = 9))
    ggsave(file.path("Figures/postHoc_traits", paste0("Forest_posthoc_attenuation_", Forest_response_term, "_", fit_name, ".png")), attenuation_plot, width = 11, height = 9, bg = "white")
    print(attenuation_plot)
  }
}
