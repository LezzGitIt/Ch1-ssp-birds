## PhD birds in silvopastoral landscapes ##
# Post-hoc functional traits model 

## Objective: Understand if response to silvopasture is influenced by species' morphological and life-history functional traits 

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
contrasts <- c("Lf_vs_pasture", "Dt_vs_pasture", "Lf_vs_forest", "Dt_vs_forest")
### Habitats compared at a distance to the forest edge each one's data support, as in the marginal-effects figures and the report: pasture and silvopasture at a shared distance outside forest, forest at its median depth inside forest
# A silvopasture type vs pasture is that type's Habitat_split coefficient, as the open habitats share the reference distance and distance enters additively; a type vs forest is (its coefficient + Dist_open slope x reference distance) minus (Habitat_splitBosque + Dist_inside slope x reference depth), since the raw HabitatSsp minus HabitatBosque compares them at the forest edge, where no pasture point lies
Ref_open_m <- 100
# Trait attenuation: refit the trait models on nested species subsets, keeping species with at least each number of point-count visits with a detection (1 = every species), for every distinct subset down to the minimum number of species, for these contrasts
run_attenuation <- TRUE
Attenuation_min_species <- 46
# Cutoffs run before the full grid, which run first so their seeded draws are unchanged and label the x-axis (19, 10, 5, 2, 1, 50, 33, 25 visits = 97, 120, 158, 217, 271, 46, 66, 81 species on the 271-species fit)
Attenuation_labeled_cutoffs <- c(19, 10, 5, 2, 1, 50, 33, 25)
## Forest-point silvopasture slopes (last section, ported from Fd-pd's 04_Trait_posthoc.R on 2026-12-06): do traits explain how occupancy at forest points responds to silvopasture cover in the surrounding 50-300 m ring? The response is each species' Ssp_cw_ring slope draws from the forest-only fit of all species detected at forest points (the forest-point section of spOccupancy_temporal.R), regressed on forest-relevant traits in one model (user, 2026-12-15: its own traits, not the trait-group models above)
run_forest_traits <- TRUE
### Fit pinned by name, named by its group: all species with at least 5 detections at forest points, landscape canopy at 1.5 km (short fit made in the Fd-pd repo, 2026-12-03, moved here; silvopasture slopes nearly identical at every scale-of-effect radius); to be replaced by a refit from the forest-point section of spOccupancy_temporal.R with every species detected at forest points at least once
Forest_fit_path <- c(Forest_all = "Derived/Rdata/Model_output/Temporal/Forest_groups/Occ_mod_134spp_Forest_all_forest_f1_ring_pr_phi66_ch50_lstart_soe1500_short_2026-12-03.rds")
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
  forest_draws <- species_draws("Habitat_splitBosque") + species_draws("Dist_inside") * d_in
  y_draws_l <- list(
    Lf_vs_pasture = species_draws("Habitat_splitLive_fence"),
    Dt_vs_pasture = species_draws("Habitat_splitDispersed_trees"),
    Lf_vs_forest = species_draws("Habitat_splitLive_fence") + species_draws("Dist_open") * d_open - forest_draws,
    Dt_vs_forest = species_draws("Habitat_splitDispersed_trees") + species_draws("Dist_open") * d_open - forest_draws
  )
} else {
  y_draws_l <- Saved_draws$contrast_draws
}
y_draws_l <- y_draws_l[contrasts]
# Species order (and the threatened-species section) from the mean of the two silvopasture types' effects vs pasture
y_draws <- (y_draws_l$Lf_vs_pasture + y_draws_l$Dt_vs_pasture) / 2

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
## General format - Ensure species line up in Ft and y_draws
Spp <- str_replace(names(y_draws), "_", " ")
Ft_spp <- Ft %>%
  filter(Species_ayerbe %in% Spp) %>%
  rename(HWI = `Hand-Wing.Index`) %>%
  mutate(Species_ayerbe = factor(Species_ayerbe, levels = Spp),
         Trophic.Level = ifelse(
           Trophic.Level == "Scavenger", "Carnivore", Trophic.Level)
         ) %>%
  arrange(Species_ayerbe) %>%
  mutate(across(where(is.numeric), scale)) %>% 
  select(-Species_bl) %>% 
  distinct()

# >Morphology -------------------------------------------------------------
covariates_morph <- c("Body_size", "HWI", "Beak_size", "Beak_shape")
Ft_morph <- Ft_spp %>% 
  select(Species_ayerbe, all_of(covariates_morph)) %>%
  # postHocLM cannot accept any missing values in covariates
  filter(if_all(all_of(covariates_morph), ~ !is.na(.x)))

# Create list required by postHocLM
Spp_morph <- Ft_morph %>% pull(Species_ayerbe) %>%
  str_replace(" ", "_")
postHoc_l_morph <- list(y = y_draws %>% select(all_of(Spp_morph)), covs = Ft_morph)

# >Eye --------------------------------------------------------------------
Ft_eye <- Ft_spp %>% filter(!is.na(Eye_resid)) %>% 
  select(Species_ayerbe, Eye_resid)
Spp_eye <- Ft_eye %>% pull(Species_ayerbe) %>% 
  str_replace(" ", "_")
y_draws_eye <- y_draws %>% select(all_of(Spp_eye)) 

# List required by postHocLM
postHoc_l_eye <- list(y = y_draws_eye, covs = Ft_eye)

# >Life-history -----------------------------------------------------------
covariates_lh <- c("Habitat.Density", "Migration_avo", "Trophic.Level", "Gen_length")
covariates_specialization <- c("Elev_range", "Range.Size", "Forest_specialization", "Habitat_breadth", "Diet_breadth") # "Ecological_specialization"
Ft_lh <- Ft_spp %>% 
  select(Species_ayerbe, all_of(c(covariates_lh, covariates_specialization))) %>%
  # Residents are the reference, so the migration coefficients compare long-distance and partial migrants with resident species
  mutate(Migration_avo = fct_relevel(Migration_avo, "Sedentary")) %>%
  # postHocLM cannot accept any missing values in covariates
  filter(if_all(all_of(c(covariates_lh, covariates_specialization)), ~ !is.na(.x)))
Spp_lh <- Ft_lh %>% pull(Species_ayerbe) %>%
  str_replace(" ", "_")
postHoc_l_lh <- list(y = y_draws %>% select(all_of(Spp_lh)), covs = Ft_lh)

# >Clutch -----------------------------------------------------------------
# Clutch_mean (95 of 99 species) rather than BirdLife's Clutch_bl (68 of 99; r = 0.85)
Ft_clutch <- Ft_spp %>% filter(!is.na(Clutch_mean)) %>%
  select(Species_ayerbe, Clutch_mean)
Spp_clutch <- Ft_clutch %>% pull(Species_ayerbe) %>% 
  str_replace(" ", "_")
y_draws_clutch <- y_draws %>% select(all_of(Spp_clutch))

# List required by postHocLM
postHoc_l_clutch <- list(y = y_draws_clutch, covs = Ft_clutch)

# >Nesting ----------------------------------------------------------------
# Nest location
# N_nest_locs_sheard (Sheard et al. 2024 first; every location across three handbooks) or N_nest_locs_bb (BIRDBASE first; typical substrates); 89 of 99 species each, r = 0.78
covariates_nest_loc <- c("Nest_ground_bush", "N_nest_locs_sheard")
Ft_nesting <- Ft_spp %>% 
  select(Species_ayerbe, all_of(covariates_nest_loc)) %>%
  # postHocLM cannot accept any missing values in covariates
  filter(if_all(all_of(covariates_nest_loc), ~ !is.na(.x)))
Spp_nesting <- Ft_nesting %>% pull(Species_ayerbe) %>% 
  str_replace(" ", "_")
y_draws_nesting <- y_draws %>% select(all_of(Spp_nesting))
postHoc_l_nesting <- list(y = y_draws_nesting, covs = Ft_nesting)

# Nest exposure
Ft_nest_exp <- Ft_spp %>% 
  filter(!is.na(Nest_exposure)) %>% 
  select(Species_ayerbe, Nest_exposure)
Spp_nest_exp <- Ft_nest_exp %>% pull(Species_ayerbe) %>% 
  str_replace(" ", "_")
y_draws_nest_exp <- y_draws %>% select(all_of(Spp_nest_exp))
postHoc_l_nest_exp <- list(y = y_draws_nest_exp, covs = Ft_nest_exp)

# Examine correlations ----------------------------------------------------
# Morphology
Ft_spp %>% 
  select(all_of(covariates_morph), Mass, Tarsus.Length, Tail.Length) %>%
  GGally::ggcorr(label = T, label_size = 2, label_round = 2, hjust = 0.75, size = 3, layout.exp = 1.01)

# Genearl life-history covariates (categorical)
if(FALSE){
  Ft_spp %>% 
    select(all_of(covariates_lh)) %>% 
    GGally::ggpairs()
}

# Specialization covariates
Ft_spp %>% 
  select(Species_ayerbe, all_of(covariates_specialization), Ecological_specialization) %>% 
  GGally::ggcorr(label = T, label_size = 2, label_round = 2, hjust = 0.75, size = 3, layout.exp = 1.01)

# Run model ---------------------------------------------------------------
## One trait model per group of traits; each data list pairs a trait table with the occupancy-draw columns of its species
# Morph variables: Mass + HWI + Tarsus.Length + Tail.Length + Beak_size + Beak_shape
Morph_form <- as.formula(paste("~" , paste(covariates_morph, collapse = " + ")))
# Lh vars: Range.Size + Elev_range + Habitat.Density + Migration + Trophic.Level
lh_form <- as.formula(paste("~" , paste(covariates_lh, collapse = " + ")))
specialization_form <- as.formula(paste("~" , paste(covariates_specialization, collapse = " + ")))
Nesting_form <- as.formula(paste("~" , paste(covariates_nest_loc, collapse = " + ")))
postHoc_forms <- list(Morphology = Morph_form, Eye_size = ~Eye_resid, Life_history = lh_form, Specialization = specialization_form, Clutch_size = ~Clutch_mean, Nest_location = Nesting_form, Nest_exposure = ~Nest_exposure)
postHoc_data <- list(Morphology = postHoc_l_morph, Eye_size = postHoc_l_eye, Life_history = postHoc_l_lh, Specialization = postHoc_l_lh, Clutch_size = postHoc_l_clutch, Nest_location = postHoc_l_nesting, Nest_exposure = postHoc_l_nest_exp)
# postHocLM pairs trait rows with occupancy-draw columns by position, so the species must match in the same order
iwalk(postHoc_data, \(d, nm) if (!identical(str_replace(as.character(d$covs$Species_ayerbe), " ", "_"), colnames(d$y))) stop(nm, ": trait-table species do not match the occupancy-draw columns"))

## Every model for each contrast, swapping in that contrast's draws for the same species
postHoc_fits <- map(y_draws_l, \(y_contrast) imap(postHoc_data, \(d, nm) postHocLM(formula = postHoc_forms[[nm]], data = list(y = y_contrast[, colnames(d$y)], covs = d$covs))))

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

## Posterior of every coefficient, one plot per contrast x model
iwalk(postHoc_fits, \(fits, contrast) iwalk(fits, \(fit, nm) {
  print(format.for.plotting(fit$beta.samples) %>% plot_half_eye(y_var = param, N_species = nrow(postHoc_data[[nm]]$covs)) + labs(subtitle = paste(contrast, nm, sep = ": ")))
}))

# Save summary ------------------------------------------------------------
# One row per contrast x trait-model coefficient (posterior mean, 95% CrI, P(>0)) with the number of species and the median Bayesian R2, read by the progress report; the file name carries the occupancy fit's name so a summary is never attributed to another fit
postHoc_summary <- imap(postHoc_fits, \(fits, contrast) imap(fits, \(fit, nm) {
  posthoc_fit_summary(fit, postHoc_data[[nm]]$covs) %>% mutate(Contrast = contrast, Model = nm, .before = 1)
}) %>% list_rbind()) %>%
  list_rbind() %>%
  mutate(across(c(Mean, Lower, Upper, P_positive, Bayes_R2), \(x) round(x, 3)))
write_csv(postHoc_summary, paste0("Derived/Excels/postHoc/postHoc_traits_", sub("\\.rds$", "", basename(Occ_mod_path)), ".csv"))

## Coefficient plot of every trait model by contrast (the progress report draws the same plot), named after the occupancy fit
dir.create("Figures/postHoc_traits", showWarnings = FALSE)
postHoc_plot <- plot_posthoc_traits(postHoc_summary)
ggsave(paste0("Figures/postHoc_traits/postHoc_traits_", sub("\\.rds$", "", basename(Occ_mod_path)), ".png"), postHoc_plot, width = 9, height = 6, bg = "white")
print(postHoc_plot)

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
      posthoc_fit_summary(sub$fit, sub$covs) %>% mutate(Cutoff = cutoff, Species_in_set = length(keep), Contrast = contrast, Model = nm, .before = 1)
    }) %>% list_rbind()) %>% list_rbind()
  }) %>%
    list_rbind() %>%
    mutate(across(c(Mean, Lower, Upper, P_positive, Bayes_R2), \(x) round(x, 3)))
  attenuation_name <- paste0("postHoc_traits_attenuation_split_", sub("\\.rds$", "", basename(Occ_mod_path)))
  write_csv(attenuation_summary, paste0("Derived/Excels/postHoc/", attenuation_name, ".csv"))

  ## Each trait coefficient against the number of species in the subset (log axis): line = posterior mean, band = 95% CrI, one point per subset, filled where the 95% CrI excludes zero
  attenuation_long <- attenuation_summary %>%
    filter(Term != "(Intercept)") %>%
    mutate(Term_label = coalesce(posthoc_term_labels[Term], Term),
           Excludes_zero = Lower > 0 | Upper < 0,
           # Compared habitat (panel) and silvopasture type (color)
           Comparison = if_else(str_detect(Contrast, "pasture$"), "vs. pasture", "vs. forest") %>% fct_relevel("vs. pasture"),
           Series = recode(str_extract(Contrast, "^[A-Za-z]+"), Lf = "Live fences", Dt = "Dispersed trees") %>% fct_relevel("Live fences", "Dispersed trees"))
  # Ribbons and lines take the series color; points are filled with it only where the CrI excludes zero
  attenuation_layers <- list(
    geom_hline(yintercept = 0, linetype = "dashed"),
    geom_ribbon(aes(ymin = Lower, ymax = Upper, fill = Series), alpha = 0.15, color = NA),
    geom_line(aes(color = Series)),
    geom_point(aes(color = Series), shape = 21, fill = "white", size = 1, data = \(d) filter(d, !Excludes_zero)),
    geom_point(aes(color = Series, fill = Series), shape = 21, size = 1.3, data = \(d) filter(d, Excludes_zero)),
    scale_x_log10(breaks = map_int(Attenuation_labeled_cutoffs, \(cutoff) sum(N_det >= cutoff))),
    labs(x = "Species in the subset (log scale)", y = "Trait coefficient (posterior mean, 95% CrI)", color = NULL, fill = NULL),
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
