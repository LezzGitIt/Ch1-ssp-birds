## PhD birds in silvopastoral landscapes ##
# Prior sensitivity of the multi-season occupancy fits, without refitting: the posterior draws are importance-weighted from the fitted priors to alternative priors, and the community means, the among-species variances, the species' coefficients and the trait models (postHocLM) built on the species' habitat contrasts are compared before and after; plus priorsense's power-scaling diagnostic of the community-level parameters.

### Alternatives checked: (1) every occupancy community mean Normal(0, 1) instead of spOccupancy's default Normal(0, 2.72); (2) the same for the slopes only, the intercept keeping Normal(0, 2.72); (3) the variance priors swapped between spOccupancy's default inverse-gamma(0.1, 0.1) and the project's inverse-gamma(1, 0.1), on every among-species variance (occupancy and detection) and the collector-team variance.
### Each draw's weight is the density ratio of the alternative over the fitted prior at that draw's parameters, Pareto-smoothed (PSIS, the importance sampling priorsense uses); a Pareto k below the reported threshold (about 0.7) means the reweighted posterior is reliable and no refit is needed. Only community-level priors change, so the weights need only the community-level draws, which the fit summaries hold (the remote 271-species fit is checked from its local summary).
### Anything computed per draw from the same fit (species coefficients, habitat contrasts, postHocLM trait coefficients, whose draw i is fit to occupancy draw i) is reweighted with the same weights.
### The priorsense diagnostic (vignette 'Getting started') power-scales the prior and the likelihood each a little around their current strength and reports how much each moves every parameter (cumulative Jensen-Shannon distance gradient; sensitive above 0.05); for the community-level parameters the 'likelihood' is the distribution of the species' coefficients around the community means, as spOccupancy stores no per-draw data likelihood, so it needs the species draws and runs on the fit whose species draws are local.

# Load libraries ----
library(tidyverse)
library(posterior)
library(priorsense)
library(cowplot)
ggplot2::theme_set(cowplot::theme_cowplot())
source("Scripts/spOcc_fns.R")

# Configuration ----
Summary_dir <- "Derived/Rdata/Model_output/Temporal/Summaries"
Fit_dir <- "Derived/Rdata/Model_output/Temporal"
## Fits to check: label = fit name; summaries give the community level for every fit
Fits <- c(`97 species, base model` = "Occ_mod_97spp_add_split_f2_inits_2026-11-27",
          `271 species, habitat by time` = "Occ_mod_271spp_add_split_year_f2_inits_ring_pr_2026-12-04")
## Fits whose full object is on this machine, for the species-level checks and the priorsense diagnostic
Species_level_fits <- c("Occ_mod_97spp_add_split_f2_inits_2026-11-27")
## Fitted community-mean prior variance (the fits set no beta.comm.normal, so spOccupancy's 2.72) and the alternative
Comm_var_fitted <- 2.72
Comm_var_new <- 1
## Variance priors (inverse-gamma shape, scale): fits whose names carry _pr_ used the project's on every variance, earlier fits spOccupancy's default; each fit is reweighted to the other
Var_prior_project <- c(shape = 1, scale = 0.1)
Var_prior_default <- c(shape = 0.1, scale = 0.1)
Alternatives <- c(all_means = "Community means N(0, 1)", slopes = "Slopes N(0, 1), intercept N(0, 2.72)", variances = "Variance priors swapped")
## Habitat contrast computed per draw, besides the coefficients themselves (logit scale)
Contrast_terms <- c("Habitat_splitLive_fence", "Habitat_splitDispersed_trees")
## Trait models on the 271-species fit's species habitat contrasts (saved by the trait script on the remote), refit on nested species subsets by visits with a detection, as in its attenuation section
Trait_fit <- "Occ_mod_271spp_add_split_year_f2_inits_ring_pr_2026-12-04"
Trait_contrast_draws <- paste0("Derived/Rdata/postHoc_traits/contrast_draws_", Trait_fit, ".rds")
Trait_cutoffs <- c(19, 10, 5, 2, 1)
Trait_contrasts <- c("Lf_vs_pasture", "Dt_vs_pasture", "Lf_vs_forest", "Dt_vs_forest")
Trait_seed <- 20261105
Fig_dir <- "Figures/Prior_checks"
Table_dir <- "Derived/Excels/Prior_checks"

# Functions ----
## Draws as a posterior draws_df, chains in blocks (spOccupancy stacks chains in order)
as_chain_draws <- function(mat, n_chains) {
  n_per_chain <- nrow(mat) / n_chains
  as_draws_df(bind_cols(as_tibble(mat), tibble(.chain = rep(seq_len(n_chains), each = n_per_chain), .iteration = rep(seq_len(n_per_chain), n_chains))))
}

## Log density of the inverse-gamma(shape, scale) distribution
ld_invgamma <- \(x, shape, scale) shape * log(scale) - lgamma(shape) - (shape + 1) * log(x) - scale / x

## Every variance with an inverse-gamma prior in a fit summary's draws (among-species variances of occupancy and detection coefficients, collector-team variance)
variance_draws <- function(draws) cbind(draws$tau.sq.beta, draws$tau.sq.alpha, draws$sigma.sq.p)

## Per-draw log density ratio (alternative over fitted prior) for each alternative; beta_comm = occupancy community-mean draws, variances = variance_draws(), var_fitted / var_new = inverse-gamma parameters
prior_log_ratios <- function(beta_comm, variances, comm_var_fitted, comm_var_new, var_fitted, var_new) {
  normal_ratio <- \(b) rowSums(dnorm(b, 0, sqrt(comm_var_new), log = TRUE) - dnorm(b, 0, sqrt(comm_var_fitted), log = TRUE))
  list(all_means = normal_ratio(beta_comm),
       slopes = normal_ratio(beta_comm[, colnames(beta_comm) != "(Intercept)", drop = FALSE]),
       variances = rowSums(ld_invgamma(variances, var_new[["shape"]], var_new[["scale"]]) - ld_invgamma(variances, var_fitted[["shape"]], var_fitted[["scale"]])))
}

## Normalized Pareto-smoothed importance weights from per-draw log ratios, with Pareto k, its sample-size threshold and the weighted effective sample size; the draws are thinned (every 75th iteration), so they are treated as independent
psis_weights <- function(log_ratio) {
  ps <- loo::psis(log_ratio, r_eff = 1)
  w <- as.vector(weights(ps, log = FALSE, normalize = TRUE))
  list(weights = w, pareto_k = loo::pareto_k_values(ps), k_threshold = min(1 - 1 / log10(length(w)), 0.7), ess = 1 / sum(w^2))
}

## Weighted quantile (step function of the weighted empirical distribution)
weighted_quantile <- function(x, w, probs) {
  o <- order(x)
  cw <- cumsum(w[o])
  map_dbl(probs, \(p) x[o][which(cw >= p)[1]])
}

## Posterior summaries of every column, unweighted (fitted prior) and weighted (alternative prior), with the shift of the posterior mean in units of the fitted posterior SD
compare_posteriors <- function(mat, weights) {
  map(colnames(mat), \(v) {
    x <- mat[, v]
    q_fit <- quantile(x, c(0.025, 0.5, 0.975), names = FALSE)
    q_new <- weighted_quantile(x, weights, c(0.025, 0.5, 0.975))
    tibble(Variable = v, Median_fitted = q_fit[2], Lower_fitted = q_fit[1], Upper_fitted = q_fit[3], P_pos_fitted = mean(x > 0),
           Median_new = q_new[2], Lower_new = q_new[1], Upper_new = q_new[3], P_pos_new = sum(weights * (x > 0)),
           Mean_shift_in_SD = (sum(weights * x) - mean(x)) / sd(x))
  }) %>% list_rbind()
}

## compare_posteriors() under every alternative's weights, stacked with an Alternative column
compare_alternatives <- function(mat, weights_l) imap(weights_l, \(w, alt) compare_posteriors(mat, w$weights) %>% mutate(Alternative = Alternatives[[alt]], Pareto_k = w$pareto_k, .before = 1)) %>% list_rbind()

## Species coefficient draws from a full fit, cached next to its summary so the ~2 GB object is read once
species_draws <- function(fit_name) {
  cache <- file.path(Summary_dir, paste0(fit_name, "_beta_draws.rds"))
  if (!file.exists(cache)) {
    fit <- readRDS(file.path(Fit_dir, paste0(fit_name, ".rds")))
    saveRDS(list(beta.comm = fit$beta.comm.samples, beta = fit$beta.samples, n_chains = fit$n.chains), cache)
    rm(fit); gc()
  }
  # Plain matrices: coda's mcmc class flattens to a vector in as_tibble()
  map(readRDS(cache), \(x) if (is.matrix(x)) matrix(x, nrow(x), dimnames = dimnames(x)) else x)
}

## priorsense data for the community level: draws of the occupancy community means and among-species variances; log prior = their priors; log likelihood = the species' coefficients' normal density around the community means
community_priorsense_data <- function(beta_comm, tau_sq, beta_species, n_chains, comm_var, var_prior) {
  terms <- colnames(beta_comm)
  log_lik <- rowSums(sapply(terms, \(k) rowSums(dnorm(beta_species[, startsWith(colnames(beta_species), paste0(k, "-")), drop = FALSE], beta_comm[, k], sqrt(tau_sq[, k]), log = TRUE))))
  lprior <- rowSums(dnorm(beta_comm, 0, sqrt(comm_var), log = TRUE)) + rowSums(ld_invgamma(tau_sq, var_prior[["shape"]], var_prior[["scale"]]))
  # Readable names for the diagnostic and its plots
  short <- str_replace_all(terms, c("^\\(Intercept\\)$" = "Intercept", "Habitat_split" = "", "Bosque" = "Forest", ":" = "_x_"))
  draws <- cbind(`colnames<-`(beta_comm, paste0("Mean_", short)), `colnames<-`(tau_sq[, terms], paste0("Var_", short)))
  create_priorsense_data(as_chain_draws(draws, n_chains), log_prior = as_chain_draws(cbind(lprior = lprior), n_chains), log_lik = as_chain_draws(cbind(log_lik = log_lik), n_chains))
}

## Trait tables and formulas from the trait script, evaluated from its trait-formatting section to its model run, with a fit's contrast draws standing in for the full fit (the tables depend only on which species the draws hold); returns the environment holding postHoc_data and postHoc_forms
trait_model_inputs <- function(script, y_draws, from = "# >PCA", to = "# Examine correlations", model_lines = "^(Morph_form|lh_form|specialization_form|Nesting_form|postHoc_forms|postHoc_data) <- ") {
  lines <- readLines(script)
  start <- which(startsWith(lines, from))
  end <- which(startsWith(lines, to))
  # Fail loudly if the trait script no longer has the lines this relies on
  if (length(start) != 1 || length(end) != 1 || end <= start) stop("The trait script has no single '", from, "' section before '", to, "'")
  env <- new.env(parent = globalenv())
  env$y_draws <- y_draws
  eval(parse(text = grep("^Ft <- read_csv", lines, value = TRUE)), envir = env)
  # The PCA section draws biplots; keep them off any open device
  pdf(NULL)
  eval(parse(text = lines[start:(end - 1)]), envir = env)
  dev.off()
  eval(parse(text = grep(model_lines, lines, value = TRUE)), envir = env)
  env
}

# Weights for every fit and alternative ----
summaries <- map(Fits, \(fit_name) readRDS(file.path(Summary_dir, paste0(fit_name, "_summary.rds"))))
weights <- imap(Fits, \(fit_name, label) {
  s <- summaries[[label]]
  var_fitted <- if (str_detect(fit_name, "_pr_")) Var_prior_project else Var_prior_default
  var_new <- if (str_detect(fit_name, "_pr_")) Var_prior_default else Var_prior_project
  map(prior_log_ratios(s$draws$beta.comm, variance_draws(s$draws), Comm_var_fitted, Comm_var_new, var_fitted, var_new), psis_weights)
})
weight_diagnostics <- imap(weights, \(w_l, label) imap(w_l, \(w, alt) tibble(Fit = label, Alternative = Alternatives[[alt]], Pareto_k = w$pareto_k, K_threshold = w$k_threshold, Weighted_ESS = w$ess)) %>% list_rbind()) %>% list_rbind()
print(weight_diagnostics)

# Community level ----
## Community means, the live fence minus dispersed trees contrast, and the occupancy among-species variances
comm_results <- imap(Fits, \(fit_name, label) {
  s <- summaries[[label]]
  beta_comm <- s$draws$beta.comm
  tau_sq <- s$draws$tau.sq.beta
  mat <- cbind(beta_comm, `Live fence minus dispersed trees` = beta_comm[, Contrast_terms[1]] - beta_comm[, Contrast_terms[2]], `colnames<-`(tau_sq, paste0("Variance: ", colnames(tau_sq))))
  compare_alternatives(mat, weights[[label]]) %>% mutate(Fit = label, N_draws = nrow(mat), .before = 1)
}) %>% list_rbind()

dir.create(Table_dir, recursive = TRUE, showWarnings = FALSE)
write_csv(weight_diagnostics %>% mutate(across(where(is.numeric), \(x) round(x, 3))), file.path(Table_dir, "Prior_sensitivity_weights.csv"))
comm_results %>% mutate(across(where(is.numeric), \(x) round(x, 3))) %>% write_csv(file.path(Table_dir, "Prior_sensitivity_community_means.csv"))
comm_results %>% group_by(Fit, Alternative) %>% summarise(Max_abs_shift_in_SD = max(abs(Mean_shift_in_SD)), Max_abs_change_P_pos = max(abs(P_pos_new - P_pos_fitted)[!str_detect(Variable, "^Variance")]), .groups = "drop") %>% print()

# Species level ----
species_results <- map(Species_level_fits, \(fit_name) {
  label <- names(Fits)[Fits == fit_name]
  d <- species_draws(fit_name)
  stopifnot(nrow(d$beta) == nrow(summaries[[label]]$draws$beta.comm))
  compare_alternatives(d$beta, weights[[label]]) %>% mutate(Fit = label, .before = 1)
}) %>% list_rbind()
species_results %>% mutate(across(where(is.numeric), \(x) round(x, 3))) %>% write_csv(file.path(Table_dir, "Prior_sensitivity_species.csv"))
species_results %>% group_by(Alternative) %>% summarise(Median_abs_shift = median(abs(Mean_shift_in_SD)), Max_abs_shift = max(abs(Mean_shift_in_SD)), N_cross_0.9 = sum((P_pos_fitted >= 0.9) != (P_pos_new >= 0.9))) %>% print()

# Power-scaling diagnostic (priorsense) ----
ps_data <- map(Species_level_fits, \(fit_name) {
  label <- names(Fits)[Fits == fit_name]
  s <- summaries[[label]]
  d <- species_draws(fit_name)
  community_priorsense_data(d$beta.comm, s$draws$tau.sq.beta, d$beta, d$n_chains, Comm_var_fitted, if (str_detect(fit_name, "_pr_")) Var_prior_project else Var_prior_default)
}) %>% set_names(names(Fits)[match(Species_level_fits, Fits)])
ps_results <- imap(ps_data, \(pd, label) powerscale_sensitivity(pd) %>% as_tibble() %>% mutate(Fit = label, .before = 1)) %>% list_rbind()
ps_results %>% mutate(across(where(is.numeric), \(x) round(x, 3))) %>% write_csv(file.path(Table_dir, "Prior_sensitivity_powerscale.csv"))
print(ps_results, n = Inf)

# Trait models on the 271-species fit ----
trait_draws <- readRDS(Trait_contrast_draws)
trait_label <- names(Fits)[Fits == Trait_fit]
stopifnot(all(map_int(trait_draws$contrast_draws, nrow) == nrow(summaries[[trait_label]]$draws$beta.comm)))
trait_env <- trait_model_inputs("Scripts/postHoc_ft.R", trait_draws$contrast_draws[[Trait_contrasts[1]]])
N_det <- trait_draws$n_detect_visits
set.seed(Trait_seed)
trait_results <- map(Trait_cutoffs, \(cutoff) {
  keep <- names(N_det)[N_det >= cutoff]
  imap(trait_draws$contrast_draws[Trait_contrasts], \(y_contrast, contrast) imap(trait_env$postHoc_data, \(d, nm) {
    sub <- posthoc_subset_fit(y_contrast, d, trait_env$postHoc_forms[[nm]], keep)
    b <- as.matrix(sub$fit$beta.samples)
    # postHocLM draw i is fit to occupancy draw i, so the occupancy fit's weights apply row by row
    stopifnot(nrow(b) == nrow(y_contrast))
    compare_alternatives(b, weights[[trait_label]]) %>% mutate(Cutoff = cutoff, Species_in_set = length(keep), Contrast = contrast, Model = nm, .before = 1)
  }) %>% list_rbind()) %>% list_rbind()
}) %>% list_rbind()
trait_results %>% mutate(across(where(is.numeric), \(x) round(x, 3))) %>% write_csv(file.path(Table_dir, "Prior_sensitivity_traits_271.csv"))
trait_results %>%
  filter(Variable != "(Intercept)") %>%
  mutate(Excludes_0_fitted = Lower_fitted > 0 | Upper_fitted < 0, Excludes_0_new = Lower_new > 0 | Upper_new < 0) %>%
  group_by(Alternative, Species_in_set) %>%
  summarise(Median_abs_shift = median(abs(Mean_shift_in_SD)), Max_abs_shift = max(abs(Mean_shift_in_SD)), N_CrI_status_changes = sum(Excludes_0_fitted != Excludes_0_new), N_coefficients = n(), .groups = "drop") %>%
  print(n = Inf)

# Figures ----
dir.create(Fig_dir, recursive = TRUE, showWarnings = FALSE)
alt_colors <- set_names(c("grey40", "#0072B2", "#56B4E9", "#D55E00"), c("Fitted priors", Alternatives))

## 1) Community means and the live fence minus dispersed trees contrast (logit) under the fitted priors and each alternative
comm_long <- comm_results %>%
  filter(!str_detect(Variable, "^Variance")) %>%
  select(Fit, Alternative, Variable, Median_new, Lower_new, Upper_new) %>%
  rename(Median = Median_new, Lower = Lower_new, Upper = Upper_new) %>%
  bind_rows(comm_results %>% filter(!str_detect(Variable, "^Variance")) %>% distinct(Fit, Variable, .keep_all = TRUE) %>% mutate(Alternative = "Fitted priors", Median = Median_fitted, Lower = Lower_fitted, Upper = Upper_fitted) %>% select(Fit, Alternative, Variable, Median, Lower, Upper)) %>%
  mutate(Alternative = factor(Alternative, levels = names(alt_colors)), Variable = fct_rev(fct_inorder(Variable)))
comm_plot <- ggplot(comm_long, aes(Median, Variable, colour = Alternative)) +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_pointrange(aes(xmin = Lower, xmax = Upper), position = position_dodge(width = 0.7), size = 0.2) +
  facet_wrap(~ Fit, scales = "free_x") +
  scale_colour_manual(values = alt_colors) +
  labs(x = "Community mean (logit; median and 95% interval)", y = NULL, colour = NULL) +
  guides(colour = guide_legend(ncol = 2)) +
  theme(legend.position = "bottom")
ggsave(file.path(Fig_dir, "Prior_sensitivity_community_means.png"), comm_plot, width = 11, height = 7, bg = "white")
print(comm_plot)

## 2) Species' coefficients: shift of each posterior mean in posterior SDs, by term and alternative
species_plot <- species_results %>%
  mutate(Term = fct_inorder(str_remove(Variable, "-.*$")), Alternative = factor(Alternative, levels = Alternatives)) %>%
  ggplot(aes(Mean_shift_in_SD, fct_rev(Term), colour = Alternative)) +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_boxplot(outlier.size = 0.5, position = position_dodge(width = 0.8)) +
  scale_colour_manual(values = alt_colors[Alternatives]) +
  labs(x = "Shift of the species' posterior mean (fitted posterior SDs)", y = NULL, colour = NULL) +
  guides(colour = guide_legend(ncol = 1)) +
  theme(legend.position = "bottom")
ggsave(file.path(Fig_dir, "Prior_sensitivity_species.png"), species_plot, width = 9, height = 8, bg = "white")
print(species_plot)

## 3) priorsense: posterior densities of the habitat community means as the prior and the likelihood are power-scaled
ps_plot <- powerscale_plot_dens(ps_data[[1]], variable = c("Mean_Intercept", "Mean_Live_fence", "Mean_Dispersed_trees", "Mean_Forest", "Var_Live_fence"))
ggsave(file.path(Fig_dir, "Prior_sensitivity_powerscale_dens.png"), ps_plot, width = 11, height = 6, bg = "white")
print(ps_plot)

## 4) Trait coefficients on the 271-species fit: shift of each posterior mean in posterior SDs against the number of species in the subset
trait_plot <- trait_results %>%
  filter(Variable != "(Intercept)") %>%
  mutate(Contrast = factor(posthoc_contrast_labels[Contrast], levels = posthoc_contrast_labels), Alternative = factor(Alternative, levels = Alternatives)) %>%
  ggplot(aes(factor(Species_in_set), Mean_shift_in_SD, colour = Alternative)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.7, seed = 1), size = 1, alpha = 0.7) +
  facet_wrap(~ Contrast) +
  scale_colour_manual(values = alt_colors[Alternatives]) +
  labs(x = "Species in the subset (visits with a detection >= 19, 10, 5, 2, 1)", y = "Shift of the trait coefficient's\nposterior mean (posterior SDs)", colour = NULL) +
  guides(colour = guide_legend(ncol = 1)) +
  theme(legend.position = "bottom")
ggsave(file.path(Fig_dir, "Prior_sensitivity_traits_271.png"), trait_plot, width = 9, height = 8, bg = "white")
print(trait_plot)
