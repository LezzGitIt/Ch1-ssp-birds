## PhD birds in silvopastoral landscapes ##
# Prior predictive check of the multi-season occupancy model: draws every parameter from the priors the fitting script uses, pushes the draws through the base model's real covariates at the surveyed location-periods to get the occupancy (and detection histories) the model expects before seeing any data, and compares the result with a tighter community-mean prior and with the observed data.

### One draw = one simulated species: community means from their Normal prior, the species' coefficients around them (inverse-gamma among-species variances), spatial factor loadings (Normal(0, 1)) times unit-variance spatial effects per location, occupancy = inverse logit of the sum at each surveyed location-period; detection likewise plus a collector-team effect; then a latent occupancy state and detections at the real visits.
### The marginal spatial effect is used (unit variance at each location); its spatial correlation does not change the distribution at a single location.
### Data and priors come from sourcing the fitting script with Build_data_only (no fit starts), so the variance priors follow Variance_prior there.

# Load libraries ----
library(tidyverse)
library(cowplot)
ggplot2::theme_set(cowplot::theme_cowplot())

# Data and priors from the fitting script ----
Build_data_only <- TRUE
source("Scripts/spOccupancy_temporal.R")

# Configuration ----
## Model whose occupancy formula is checked (a name in occ_formulas)
Model <- "add_split"
## Prior draws (simulated species); 2,000 puts the Monte Carlo SE of a 20% tail share at about 1 percentage point
N_draws <- 2000
Seed <- 20261206
## Occupancy below / above these counts as piled at an extreme
Extreme_lo <- 0.01
Extreme_hi <- 0.99
## Draws shown in the histograms and example lines (the summary table uses all draws)
N_plot_draws <- 300
N_example_species <- 12
## Habitat level whose contrast with the reference (pasture) is shown
Contrast_level <- "Live_fence"
## Priors: the fitting script's (spOccupancy's default Normal(0, 2.72) community means unless its priors list sets them) and a tighter community-mean variance for occupancy only; detection keeps the fitting script's priors in both
default_ig <- c(0.1, 0.1)
Comm_var_occ <- if (is.null(priors$beta.comm.normal)) 2.72 else priors$beta.comm.normal[[2]]
Comm_var_det <- if (is.null(priors$alpha.comm.normal)) 2.72 else priors$alpha.comm.normal[[2]]
Tau_beta_ig <- unlist(priors$tau.sq.beta.ig %||% default_ig)
Tau_alpha_ig <- unlist(priors$tau.sq.alpha.ig %||% default_ig)
Sigma_p_ig <- unlist(priors$sigma.sq.p.ig %||% default_ig)
Prior_settings <- c(`Current priors` = Comm_var_occ, `Community means N(0, 1)` = 1)
Fig_dir <- "Figures/Prior_checks"
Table_dir <- "Derived/Excels/Prior_checks"

# Functions ----
## Inverse-gamma draws in spOccupancy's (shape, rate) parameterization
r_inv_gamma <- \(n, shape, rate) 1 / rgamma(n, shape = shape, rate = rate)

## One species' coefficients: community means from Normal(0, comm_var), then the species' values around them with inverse-gamma among-species variances
draw_species_coefs <- function(n_coefs, comm_var, tau_ig) {
  comm_mean <- rnorm(n_coefs, 0, sqrt(comm_var))
  rnorm(n_coefs, comm_mean, sqrt(r_inv_gamma(n_coefs, tau_ig[1], tau_ig[2])))
}

## Surveyed location-periods (any visit with data) with the covariates a formula needs; site-level covariates are vectors, period-level ones location x period matrices
surveyed_cells <- function(data_list, covariates) {
  surveyed <- apply(!is.na(data_list$y[1, , , , drop = FALSE]), c(2, 3), any)
  idx <- which(surveyed, arr.ind = TRUE)
  covs <- map(data_list$occ.covs[covariates], \(x) if (is.null(dim(x))) x[idx[, 1]] else x[idx])
  bind_cols(tibble(Site = idx[, 1], Period = idx[, 2]), as_tibble(covs))
}

## Surveyed visits with their detection covariates and the row of their location-period in the cells table
surveyed_visits <- function(data_list, covariates, cells) {
  idx <- which(!is.na(data_list$y[1, , , ]), arr.ind = TRUE)
  covs <- map(data_list$det.covs[covariates], \(x) x[idx])
  bind_cols(tibble(Cell = match(paste(idx[, 1], idx[, 2]), paste(cells$Site, cells$Period))), as_tibble(covs))
}

## Observed naive occupancy: per species, the share of surveyed location-periods with at least one detection
observed_naive_occupancy <- function(data_list, cells) {
  detected <- apply(data_list$y, c(1, 2, 3), \(v) as.numeric(any(v == 1, na.rm = TRUE)))
  apply(detected, 1, \(d) mean(d[cbind(cells$Site, cells$Period)]))
}

## One simulated species: the occupancy linear predictor built up term group by term group, its occupancy, the average habitat contrast over the surveyed cells, and the naive occupancy of detections simulated at the real visits
simulate_prior_species <- function(X_occ, cell_site, X_det, visit_cell, visit_team, contrast_col, comm_var_occ) {
  beta <- draw_species_coefs(ncol(X_occ), comm_var_occ, Tau_beta_ig)
  w <- drop(matrix(rnorm(max(cell_site) * N_factors), ncol = N_factors) %*% rnorm(N_factors))
  hab_cols <- str_detect(colnames(X_occ), "^Habitat")
  eta_intercept <- rep(beta[1], nrow(X_occ))
  eta_habitat <- eta_intercept + drop(X_occ[, hab_cols, drop = FALSE] %*% beta[hab_cols])
  eta_covariates <- drop(X_occ %*% beta)
  eta_full <- eta_covariates + w[cell_site]
  psi <- plogis(eta_full)
  # Habitat contrast at each cell's own covariates: the level's coefficient on versus every habitat dummy off
  eta_reference <- eta_full - drop(X_occ[, hab_cols, drop = FALSE] %*% beta[hab_cols])
  contrast <- mean(plogis(eta_reference + beta[contrast_col]) - plogis(eta_reference))
  alpha <- draw_species_coefs(ncol(X_det), Comm_var_det, Tau_alpha_ig)
  team_effect <- rnorm(max(visit_team), 0, sqrt(r_inv_gamma(1, Sigma_p_ig[1], Sigma_p_ig[2])))
  p <- plogis(drop(X_det %*% alpha) + team_effect[visit_team])
  z <- rbinom(length(psi), 1, psi)
  y <- rbinom(length(p), 1, z[visit_cell] * p)
  list(stages = cbind(`Intercept only` = plogis(eta_intercept), `+ habitat` = plogis(eta_habitat), `+ other covariates` = plogis(eta_covariates), `+ spatial factors` = psi),
       contrast = contrast, naive = mean(tapply(y, visit_cell, max)), p = p)
}

## Share of values piled at either extreme
share_extreme <- \(x) mean(x < Extreme_lo | x > Extreme_hi)

## Histogram of probabilities per facet, with the share at the extremes printed in each panel
prob_histogram <- function(df, facet_var, x_label) {
  labels <- df %>% group_by({{ facet_var }}) %>% summarise(Label = sprintf("%.0f%% below %.2f\n%.0f%% above %.2f", 100 * mean(Value < Extreme_lo), Extreme_lo, 100 * mean(Value > Extreme_hi), Extreme_hi), .groups = "drop")
  ggplot(df, aes(Value)) +
    geom_histogram(aes(y = after_stat(density * width)), binwidth = 0.02, boundary = 0, fill = "grey60", colour = "white") +
    geom_text(data = labels, aes(x = 0.5, y = Inf, label = Label), vjust = 1.3, size = 3.2) +
    facet_wrap(vars({{ facet_var }}), nrow = 1) +
    scale_x_continuous(breaks = c(0, 0.5, 1)) +
    labs(x = x_label, y = "Share of values")
}

# Design matrices from the real data ----
occ_formula <- occ_formulas[[Model]]
cells <- surveyed_cells(tmsOcc_l, all.vars(occ_formula))
X_occ <- model.matrix(occ_formula, cells)
det_fixed <- ~ Forest_bin + Pc_start + I(Pc_start^2) + Prob_breed + Sampling_day_log
visits <- surveyed_visits(tmsOcc_l, c(all.vars(det_fixed), "Collector_team_num"), cells)
stopifnot(!anyNA(cells), !anyNA(visits), setequal(all.vars(det.formula), c(all.vars(det_fixed), "Collector_team_num")))
X_det <- model.matrix(det_fixed, visits)
visit_team <- match(visits$Collector_team_num, sort(unique(visits$Collector_team_num)))
contrast_col <- match(paste0("Habitat_split", Contrast_level), colnames(X_occ))
cat("Surveyed location-periods:", nrow(X_occ), " visits:", nrow(X_det), " occupancy coefficients:", ncol(X_occ), " detection coefficients:", ncol(X_det), "\n")

# Simulate ----
sims <- imap(Prior_settings, \(comm_var, prior) {
  set.seed(Seed)
  map(seq_len(N_draws), \(s) simulate_prior_species(X_occ, cells$Site, X_det, visits$Cell, visit_team, contrast_col, comm_var))
})
psi_full <- map(sims, \(s) sapply(s, \(d) d$stages[, "+ spatial factors"]))
observed_naive <- observed_naive_occupancy(tmsOcc_l, cells)

# Summary table ----
prior_summary <- imap(sims, \(s, prior) {
  psi <- psi_full[[prior]]
  naive <- map_dbl(s, "naive")
  contrast <- map_dbl(s, "contrast")
  p <- unlist(map(s[seq_len(N_plot_draws)], "p"))
  tibble(Prior = prior, Comm_var_occ = Prior_settings[[prior]], Share_psi_below_lo = mean(psi < Extreme_lo), Share_psi_above_hi = mean(psi > Extreme_hi), Share_psi_05_95 = mean(psi > 0.05 & psi < 0.95),
         Median_species_share_extreme = median(apply(psi, 2, share_extreme)), Share_p_below_lo = mean(p < Extreme_lo), Share_p_above_hi = mean(p > Extreme_hi),
         Contrast_q05 = quantile(contrast, 0.05), Contrast_median = median(contrast), Contrast_q95 = quantile(contrast, 0.95), Share_abs_contrast_above_0.5 = mean(abs(contrast) > 0.5),
         Naive_q05 = quantile(naive, 0.05), Naive_median = median(naive), Naive_q95 = quantile(naive, 0.95))
}) %>%
  list_rbind() %>%
  bind_rows(tibble(Prior = "Observed species", Naive_q05 = quantile(observed_naive, 0.05), Naive_median = median(observed_naive), Naive_q95 = quantile(observed_naive, 0.95))) %>%
  mutate(across(where(is.numeric), \(x) round(x, 3)))
dir.create(Table_dir, recursive = TRUE, showWarnings = FALSE)
write_csv(prior_summary, file.path(Table_dir, paste0("Prior_predictive_summary_", Model, ".csv")))
print(prior_summary, width = Inf)

# Figures ----
dir.create(Fig_dir, recursive = TRUE, showWarnings = FALSE)
plot_draws <- seq_len(N_plot_draws)

## 1) How the U-shape builds up as term groups are added (current priors)
buildup_df <- map(sims[[1]][plot_draws], \(d) as_tibble(d$stages)) %>%
  list_rbind() %>%
  pivot_longer(everything(), names_to = "Stage", values_to = "Value") %>%
  mutate(Stage = fct_inorder(Stage))
buildup_plot <- prob_histogram(buildup_df, Stage, "Prior occupancy probability (one simulated species at one surveyed location-period)")
ggsave(file.path(Fig_dir, "Prior_occupancy_buildup.png"), buildup_plot, width = 11, height = 3.5, bg = "white")
print(buildup_plot)

## 2) Full-model prior occupancy under each prior setting
priors_df <- imap(psi_full, \(psi, prior) tibble(Prior = prior, Value = as.vector(psi[, plot_draws]))) %>% list_rbind() %>% mutate(Prior = fct_inorder(Prior))
priors_plot <- prob_histogram(priors_df, Prior, "Prior occupancy probability")
ggsave(file.path(Fig_dir, "Prior_occupancy_by_prior.png"), priors_plot, width = 7, height = 3.5, bg = "white")
print(priors_plot)

## 3) Example simulated species: each line is one species' occupancy across the surveyed location-periods, sorted
examples_df <- imap(psi_full, \(psi, prior) map(seq_len(N_example_species), \(s) tibble(Prior = prior, Species = s, Rank = seq_len(nrow(psi)), Value = sort(psi[, s]))) %>% list_rbind()) %>% list_rbind() %>% mutate(Prior = fct_inorder(Prior))
examples_plot <- ggplot(examples_df, aes(Rank, Value, group = Species)) +
  geom_line(alpha = 0.6) +
  facet_wrap(~ Prior, nrow = 1) +
  labs(x = paste0("Surveyed location-periods (1 to ", nrow(X_occ), "), sorted from the species' lowest to highest occupancy"), y = "Prior occupancy probability")
ggsave(file.path(Fig_dir, "Prior_occupancy_example_species.png"), examples_plot, width = 8, height = 3.8, bg = "white")
print(examples_plot)

## 4) Implied habitat contrast, averaged over the surveyed location-periods
contrast_df <- imap(sims, \(s, prior) tibble(Prior = prior, Contrast = map_dbl(s, "contrast"))) %>% list_rbind() %>% mutate(Prior = fct_inorder(Prior))
contrast_plot <- ggplot(contrast_df, aes(Contrast)) +
  geom_histogram(aes(y = after_stat(density * width)), binwidth = 0.025, fill = "grey60", colour = "white") +
  facet_wrap(~ Prior, nrow = 1) +
  labs(x = paste(str_replace(Contrast_level, "_", " "), "minus pasture occupancy (probability scale)"), y = "Share of simulated species")
ggsave(file.path(Fig_dir, "Prior_habitat_contrast.png"), contrast_plot, width = 7, height = 3.5, bg = "white")
print(contrast_plot)

## 5) Prior predictive data vs observed: cumulative distribution of naive occupancy (share of surveyed location-periods with a detection) across simulated and observed species; cumulative curves because the observed species pile up near 0 and would flatten a histogram
naive_df <- imap(sims, \(s, prior) tibble(Source = paste0("Simulated (", prior, ")"), Naive = map_dbl(s, "naive"))) %>%
  list_rbind() %>%
  bind_rows(tibble(Source = "Observed species", Naive = observed_naive)) %>%
  mutate(Source = fct_inorder(Source))
naive_plot <- ggplot(naive_df, aes(Naive, colour = Source)) +
  stat_ecdf(linewidth = 0.9) +
  scale_colour_manual(values = c("#0072B2", "#56B4E9", "#D55E00")) +
  labs(x = "Naive occupancy (share of surveyed location-periods with a detection)", y = "Cumulative share of species", colour = NULL) +
  guides(colour = guide_legend(ncol = 1)) +
  theme(legend.position = "bottom")
ggsave(file.path(Fig_dir, "Prior_predictive_naive_occupancy.png"), naive_plot, width = 7, height = 4.5, bg = "white")
print(naive_plot)
