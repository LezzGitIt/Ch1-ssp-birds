## PhD birds in silvopastoral landscapes ##
# Posterior predictive checks of a multi-season occupancy fit, each a section that can be run alone: time structure (survey period), habitat structure (species x habitat detection rates, composition within and between habitats), the ring silvopasture gradient (also with the spatial factors removed from the replicates), and spOccupancy's own Freeman-Tukey and chi-squared checks.

### Replicates: one per posterior draw (N_draws drawn at random from all chains, kept as joint draws). Occupancy replicate: latent occupancy drawn afresh, z_rep ~ Bernoulli(psi) (spatial factors included, species outside their range map at 0), then y_rep ~ Bernoulli(z_rep * p) at the surveyed visits, so the checks test the occupancy part of the model. Detection-only replicate: z held at its posterior draw (1 wherever the species was detected), as spOccupancy's ppcOcc() does, so it tests mainly detection.
### Bayesian p = share of draws whose replicated statistic is at least the observed one (mid-p for the discrete species rates); values near 0 or 1 flag misfit.
### Needs the full fit (psi.samples, z.samples, y); the slim copies lack them.
# Run with: caffeinate -is Rscript -e 'pdf(NULL); source("Scripts/PPC.R")' [<fit path> <label> [<section> ...]] > /tmp/ppc.log 2>&1   (sections: period, habitat, composition, frequency, ssp, ssp_now, ppcocc; all by default); or set Ppc_args to the same vector before sourcing (the remote runner run_remote_ppc.R does)

# Load libraries ----
library(tidyverse)
library(cowplot)
library(spOccupancy)
ggplot2::theme_set(cowplot::theme_cowplot())
source("Scripts/spOcc_fns.R")

# Configuration ----
## Fit and the label its outputs carry, from the command line (Rscript ... <fit path> <label> <sections>); by default row 88 of the model log (97 species, Habitat_split * Year_cont, pasture reference)
Args <- get0("Ppc_args") %||% commandArgs(trailingOnly = TRUE)
Fit_path <- if (length(Args) >= 1) Args[1] else "Derived/Rdata/Model_output/Temporal/Occ_mod_97spp_add_split_year_f2_inits_ring_pr_2026-12-15.rds"
Fit_label <- if (length(Args) >= 2) Args[2] else "row88"
All_sections <- c("period", "habitat", "composition", "frequency", "ssp", "ssp_now", "ppcocc")
run_sections <- if (length(Args) >= 3) Args[-(1:2)] else All_sections
stopifnot(all(run_sections %in% All_sections))
Time_levels <- c("13-14.Early", "13-14.Late", "16-17.Early", "16-17.Late", "19.Early", "22.Early", "24.Early", "25-26.Early")
## Habitat dummies in the fit's design matrix; the reference habitat is the one whose column is absent
Habitat_cols <- c(Pasture = "Habitat_splitPastizales", Live_fence = "Habitat_splitLive_fence", Dispersed_trees = "Habitat_splitDispersed_trees", Forest = "Habitat_splitBosque")
# The same for fits with forest split into non-riparian and riparian forest (Habitat_split_rip, forest reference) and for fits with silvopasture as one habitat (Habitat); the first set with a column in the fit is used
Habitat_cols_rip <- c(Pasture = "Habitat_split_ripPastizales", Live_fence = "Habitat_split_ripLive_fence", Dispersed_trees = "Habitat_split_ripDispersed_trees", Forest = "Habitat_split_ripBosque", Riparian_forest = "Habitat_split_ripRiparian")
Habitat_cols_combined <- c(Pasture = "HabitatPastizales", Silvopasture = "HabitatSsp", Forest = "HabitatBosque")
## Upper limits of the classes of species' observed detection frequency (number of surveyed location-periods with a detection) in the frequency section
Frequency_breaks <- c(1, 2, 5, 10, 25, 50, Inf)
## Silvopasture cover term binned in the ssp section, and its number of bins (quantiles over the surveyed location-periods)
Ssp_term <- "Ssp_cw_ring"
N_ssp_bins <- 5
## Posterior draws used (as in the fits' goodness-of-fit checks)
N_draws <- 200
Seed <- 20261218
Out_dir <- "Derived/Excels/Prior_checks"
Fig_dir <- "Figures/Diagnostics"
out_csv <- \(name) file.path(Out_dir, paste0("PPC_", name, "_", Fit_label, ".csv"))
out_fig <- \(name) file.path(Fig_dir, paste0("PPC_", name, "_", Fit_label, ".png"))
dir.create(Out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(Fig_dir, recursive = TRUE, showWarnings = FALSE)

# Functions ----
## Summary row for one statistic: observed value against its replicated draws
ppc_row <- function(observed, replicated) tibble(observed = observed, rep_median = median(replicated), rep_lo = quantile(replicated, 0.025), rep_hi = quantile(replicated, 0.975), bayes_p = mean(replicated >= observed))
round_ppc <- \(tbl) mutate(tbl, across(c(observed, rep_median, rep_lo, rep_hi), \(x) round(x, 3)), bayes_p = round(bayes_p, 3))
## Observed (red diamonds) against replicated medians and 95% intervals (grey) along a discrete x axis
plot_ppc <- function(tbl, x, facet_rows, facet_cols = NULL, y_lab) {
  ggplot(tbl, aes({{ x }}, group = 1)) +
    geom_pointrange(aes(y = rep_median, ymin = rep_lo, ymax = rep_hi), color = "grey50") +
    geom_point(aes(y = observed), color = "firebrick", size = 2.5, shape = 18) +
    facet_grid(rows = vars({{ facet_rows }}), cols = if (is.null(facet_cols)) NULL else vars(!!sym(facet_cols)), scales = "free_y") +
    labs(y = y_lab, x = NULL) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
}

# Load fit and subset draws ----
fit <- readRDS(Fit_path)
n_total <- fit$n.post * fit$n.chains
set.seed(Seed)
keep <- sort(sample.int(n_total, N_draws))
## Subset every draws-first *.samples element with the same indices so each kept draw stays a joint draw; the fit is then one chain of N_draws
for (el in grep("\\.samples$", names(fit), value = TRUE)) {
  x <- fit[[el]]
  if (is.null(dim(x)) || dim(x)[1] != n_total) next
  fit[[el]] <- if (length(dim(x)) == 2) coda::mcmc(x[keep, , drop = FALSE]) else do.call(`[`, c(list(x, keep), rep(list(TRUE), length(dim(x)) - 1), drop = FALSE))
}
fit$n.post <- N_draws
fit$n.chains <- 1
gc()

## Habitat of each location (constant across periods)
Habitat_cols <- detect(list(Habitat_cols, Habitat_cols_rip, Habitat_cols_combined), \(cols) any(cols %in% dimnames(fit$X)[[3]]))
present <-Habitat_cols[Habitat_cols %in% dimnames(fit$X)[[3]]]
reference <- setdiff(names(Habitat_cols), names(present))
stopifnot(length(reference) == 1)
hab_X <- fit$X[, 1, present, drop = FALSE][, 1, ]
habitat <- c(reference, names(present))[1 + as.vector(hab_X %*% seq_along(present))]
sp_names <- fit$sp.names
range_ind <- fit$range.ind
ssp_cov <- if (Ssp_term %in% dimnames(fit$X)[[3]]) fit$X[, , Ssp_term] else NULL

# Simulate replicate detection histories ----
y <- fit$y
## Detection probability at every visit (NA at unsurveyed visits), draws x species x site x period x replicate
p <- fitted(fit)$p.samples
psi <- fit$psi.samples
## Each species' spatial effect at each location (its loadings times the factors; constant across periods), draws x species x site, for the replicate without it
if ("ssp_now" %in% run_sections) {
  n_factors <- dim(fit$w.samples)[2]
  lambda <- array(fit$lambda.samples, c(N_draws, length(fit$sp.names), n_factors))
  lw <- aperm(sapply(seq_len(N_draws), \(d) lambda[d, , , drop = FALSE][1, , ] %*% fit$w.samples[d, , , 1], simplify = "array"), c(3, 1, 2))
  psi_now <- plogis(qlogis(psi) - as.vector(lw))
  rm(lambda); gc()
}
if (!is.null(range_ind)) {
  stopifnot(identical(dim(range_ind), dim(psi)[2:3]))
  psi <- sweep(psi, 2:3, range_ind, `*`)
}
z_post <- fit$z.samples
if (!"ppcocc" %in% run_sections) { rm(fit); gc() }
## Occupancy replicate
set.seed(Seed)
z_rep <- array(rbinom(length(psi), 1, psi), dim(psi))
rm(psi); gc()
y_rep <- array(rbinom(length(p), 1, p * as.vector(z_rep)), dim(p))
y_rep[is.na(y_rep)] <- 0
rm(z_rep); gc()
## Occupancy replicate without the spatial factors: as above, from psi with each species' spatial effect removed from its logit (ssp_now section)
if ("ssp_now" %in% run_sections) {
  if (!is.null(range_ind)) psi_now <- sweep(psi_now, 2:3, range_ind, `*`)
  set.seed(Seed + 2)
  z_rep_now <- array(rbinom(length(psi_now), 1, psi_now), dim(psi_now))
  rm(psi_now); gc()
  y_rep_now <- array(rbinom(length(p), 1, p * as.vector(z_rep_now)), dim(p))
  y_rep_now[is.na(y_rep_now)] <- 0
  rep_det_sp_now <- rowSums(y_rep_now, dims = 4) > 0
  rm(z_rep_now, y_rep_now); gc()
}
## Detection-only replicate
set.seed(Seed + 1)
y_rep_det <- array(rbinom(length(p), 1, p * as.vector(z_post)), dim(p))
y_rep_det[is.na(y_rep_det)] <- 0
rm(p, z_post); gc()

## Per location-period summaries: observed species x site x period, replicated draws x species x site x period
surveyed <- apply(!is.na(y[1, , , , drop = FALSE]), 2:3, any)
n_visits <- apply(!is.na(y[1, , , ]), 1:2, sum)
y0 <- y; y0[is.na(y0)] <- 0
obs_det_sp <- rowSums(y0, dims = 3)
rep_det_sp <- rowSums(y_rep, dims = 4) > 0
rep_det_count <- rowSums(y_rep_det, dims = 4)
rm(y_rep, y_rep_det); gc()
## Surveyed location-periods (cells) with their habitat, period and silvopasture cover
cell_idx <- which(surveyed, arr.ind = TRUE)
cell_hab <- habitat[cell_idx[, 1]]
cell_period <- Time_levels[cell_idx[, 2]]
obs_cells <- t(apply(obs_det_sp > 0, 1, \(m) m[surveyed]))                     # species x cells
rep_cells <- aperm(apply(rep_det_sp, c(1, 2), \(m) m[surveyed]), c(2, 3, 1))   # draws x species x cells
## Species detected per cell, observed (vector over cells) and replicated (draws x cells)
obs_rich <- colSums(obs_cells)
rep_rich <- apply(rep_cells, c(1, 3), sum)
if ("ssp_now" %in% run_sections) {
  rep_rich_now <- apply(aperm(apply(rep_det_sp_now, c(1, 2), \(m) m[surveyed]), c(2, 3, 1)), c(1, 3), sum)
  ## Mean spatial effect (logit) across species at each cell's location, draws x cells
  cell_lw <- apply(lw, 1, \(m) colMeans(m)[cell_idx[, 1]]) |> t()
  rm(rep_det_sp_now, lw); gc()
}
## Location-period groups by habitat ("All" pools habitats)
habitat_groups <- c("All", names(Habitat_cols))
in_habitat <- \(h) if (h == "All") rep(TRUE, length(cell_hab)) else cell_hab == h

# Survey period ----
## Species detected per location-period (occupancy replicate); detections per visit and per detected species (detection-only replicate)
if ("period" %in% run_sections) {
  obs_count <- colSums(obs_det_sp)[surveyed]
  rep_count <- apply(rep_det_count, c(1, 3, 4), sum)
  rep_count <- t(apply(rep_count, 1, \(m) m[surveyed]))
  rep_rich_det <- apply(rep_det_count > 0, c(1, 3, 4), sum)
  rep_rich_det <- t(apply(rep_rich_det, 1, \(m) m[surveyed]))
  visits <- n_visits[surveyed]
  stats <- list(
    `Species detected` = list(obs = obs_rich, rep = rep_rich),
    `Detections per visit` = list(obs = obs_count / visits, rep = sweep(rep_count, 2, visits, `/`)),
    `Detections per detected species` = list(obs = obs_count / obs_rich, rep = rep_count / rep_rich_det)
  )
  period_tbl <- expand_grid(Statistic = names(stats), Habitat = habitat_groups, Period = Time_levels) %>%
    mutate(summary = pmap(list(Statistic, Habitat, Period), \(s, h, t) {
      cells <- in_habitat(h) & cell_period == t
      if (sum(cells) == 0) return(NULL)
      st <- stats[[s]]
      bind_cols(tibble(n_locations = sum(cells)), ppc_row(mean(st$obs[cells], na.rm = TRUE), apply(st$rep[, cells, drop = FALSE], 1, mean, na.rm = TRUE)))
    })) %>%
    unnest(summary) %>%
    round_ppc() %>%
    arrange(factor(Statistic, names(stats)), factor(Habitat, habitat_groups), factor(Period, Time_levels))
  write_csv(period_tbl, out_csv("by_period"))
  print(period_tbl, n = Inf)
  period_plot <- period_tbl %>%
    mutate(Period = factor(Period, Time_levels), Statistic = factor(Statistic, names(stats)), Habitat = factor(Habitat, habitat_groups)) %>%
    plot_ppc(Period, Habitat, "Statistic", y_lab = "Mean over surveyed locations")
  ggsave(out_fig("by_period"), period_plot, width = 13, height = 11, bg = "white")
  print(period_plot)
}

# Species x habitat detection rate ----
## Share of the habitat's surveyed, in-range location-periods where the species was detected; mid-p; a calibrated check puts about 10% of species outside [0.05, 0.95] by chance, and posterior predictive p-values are conservative
if ("habitat" %in% run_sections) {
  in_range <- if (is.null(range_ind)) matrix(TRUE, length(sp_names), nrow(cell_idx)) else range_ind[, cell_idx[, 1], drop = FALSE] == 1
  species_tbl <- expand_grid(Species = sp_names, Habitat = names(Habitat_cols)) %>%
    mutate(stats = map2(Species, Habitat, \(s, h) {
      i <- match(s, sp_names)
      cells <- cell_hab == h & in_range[i, ]
      if (sum(cells) == 0) return(NULL)
      obs <- mean(obs_cells[i, cells])
      rep_rates <- rowMeans(matrix(rep_cells[, i, cells], nrow = N_draws))
      tibble(n_cells = sum(cells), observed = obs, rep_median = median(rep_rates), rep_lo = quantile(rep_rates, 0.025), rep_hi = quantile(rep_rates, 0.975), bayes_p = mean(rep_rates > obs) + 0.5 * mean(rep_rates == obs))
    })) %>%
    unnest(stats) %>%
    mutate(extreme = bayes_p < 0.05 | bayes_p > 0.95) %>%
    round_ppc() %>%
    arrange(factor(Habitat, names(Habitat_cols)), Species)
  write_csv(species_tbl, out_csv("species_habitat"))
  species_tbl %>%
    group_by(Habitat) %>%
    summarize(n_species = n(), n_extreme = sum(extreme), share_extreme = round(mean(extreme), 3), median_p = median(bayes_p), n_under = sum(bayes_p > 0.95), n_over = sum(bayes_p < 0.05)) %>%
    print()
  cat("Species x habitat cells outside [0.05, 0.95] (n_under: observed above replicated, the fit under-predicts):\n")
  species_tbl %>% filter(extreme) %>% select(Species, Habitat, n_cells, observed, rep_median, rep_lo, rep_hi, bayes_p) %>% print(n = Inf)
  species_plot <- species_tbl %>%
    mutate(Habitat = factor(Habitat, names(Habitat_cols))) %>%
    ggplot(aes(rep_median, observed)) +
    geom_abline(linetype = "dashed", color = "grey50") +
    geom_linerange(aes(xmin = rep_lo, xmax = rep_hi), color = "grey75") +
    geom_point(aes(color = extreme), size = 1.5) +
    scale_color_manual(values = c(`FALSE` = "grey30", `TRUE` = "firebrick"), guide = "none") +
    facet_wrap(~ Habitat) +
    labs(x = "Replicated detection rate (median, 95% interval)", y = "Observed detection rate")
  ggsave(out_fig("species_habitat"), species_plot, width = 9, height = 8, bg = "white")
  print(species_plot)
}

# Composition within and between habitats ----
## Sorensen dissimilarity between the species lists of every pair of surveyed location-periods, averaged within each habitat (e.g. Pasture-Pasture: pairs of two pasture location-periods) and between each pair of habitats; pairs where both lists are empty are skipped
if ("composition" %in% run_sections) {
  habitat_pairs <- expand_grid(Habitat_1 = names(Habitat_cols), Habitat_2 = names(Habitat_cols)) %>% filter(match(Habitat_1, names(Habitat_cols)) <= match(Habitat_2, names(Habitat_cols)))
  mean_sorensen <- function(det_matrix) {
    shared <- crossprod(det_matrix)
    rich <- colSums(det_matrix)
    denom <- outer(rich, rich, `+`)
    dissim <- ifelse(denom > 0, 1 - 2 * shared / denom, NA)
    diag(dissim) <- NA
    map2_dbl(habitat_pairs$Habitat_1, habitat_pairs$Habitat_2, \(h1, h2) mean(dissim[cell_hab == h1, cell_hab == h2], na.rm = TRUE))
  }
  obs_comp <- mean_sorensen(obs_cells * 1)
  rep_comp <- map(seq_len(N_draws), \(d) mean_sorensen(rep_cells[d, , ] * 1)) %>% do.call(rbind, .)
  comp_tbl <- habitat_pairs %>%
    mutate(summary = map(seq_along(obs_comp), \(k) ppc_row(obs_comp[k], rep_comp[, k]))) %>%
    unnest(summary) %>%
    round_ppc()
  write_csv(comp_tbl, out_csv("composition"))
  print(comp_tbl, n = Inf)
}

# Detection frequency ----
## Does the fit reproduce how often rare species are detected? Per species, the number of surveyed, in-range location-periods with a detection (occupancy replicate), observed against replicated; summarized (a) per species, mid-p, by class of observed frequency, and (b) as the frequency spectrum, the number of species in each class: pooling toward the community mean would show as rare species replicated too often (p < 0.05) and too few replicated species in the lowest classes
if ("frequency" %in% run_sections) {
  in_range <- if (is.null(range_ind)) matrix(TRUE, length(sp_names), nrow(cell_idx)) else range_ind[, cell_idx[, 1], drop = FALSE] == 1
  obs_freq <- rowSums(obs_cells & in_range)
  rep_freq <- t(apply(rep_cells, 1, \(m) rowSums(m & in_range)))   # draws x species
  freq_class <- \(x) cut(x, c(-Inf, Frequency_breaks), labels = paste0("<=", Frequency_breaks))
  freq_species_tbl <- tibble(Species = sp_names, observed = obs_freq, freq_class = freq_class(obs_freq), rep_median = apply(rep_freq, 2, median), rep_lo = apply(rep_freq, 2, quantile, 0.025), rep_hi = apply(rep_freq, 2, quantile, 0.975),
                             bayes_p = colMeans(rep_freq > rep(obs_freq, each = N_draws)) + 0.5 * colMeans(rep_freq == rep(obs_freq, each = N_draws))) %>%
    mutate(extreme = bayes_p < 0.05 | bayes_p > 0.95) %>%
    round_ppc()
  write_csv(freq_species_tbl, out_csv("frequency_species"))
  cat("Species detection frequency by class of observed frequency (n_over: replicated above observed, the fit over-predicts the species' detections):\n")
  freq_species_tbl %>%
    group_by(freq_class) %>%
    summarize(n_species = n(), median_p = median(bayes_p), n_over = sum(bayes_p < 0.05), n_under = sum(bayes_p > 0.95)) %>%
    print()
  freq_spectrum_tbl <- tibble(freq_class = levels(freq_class(obs_freq))) %>%
    mutate(summary = map(freq_class, \(k) ppc_row(sum(freq_class(obs_freq) == k), apply(rep_freq, 1, \(r) sum(freq_class(r) == k))))) %>%
    unnest(summary) %>%
    round_ppc()
  write_csv(freq_spectrum_tbl, out_csv("frequency_spectrum"))
  print(freq_spectrum_tbl)
  freq_plot <- freq_species_tbl %>%
    ggplot(aes(rep_median, observed)) +
    geom_abline(linetype = "dashed", color = "grey50") +
    geom_linerange(aes(xmin = rep_lo, xmax = rep_hi), color = "grey75") +
    geom_point(aes(color = extreme), size = 1.5) +
    scale_color_manual(values = c(`FALSE` = "grey30", `TRUE` = "firebrick"), guide = "none") +
    scale_x_continuous(trans = "log1p") + scale_y_continuous(trans = "log1p") +
    labs(x = "Replicated location-periods with a detection (median, 95% interval)", y = "Observed location-periods with a detection")
  ggsave(out_fig("frequency_species"), freq_plot, width = 6, height = 6, bg = "white")
  print(freq_plot)
}

# Silvopasture gradient ----
## Location-periods binned by quantiles of the ring silvopasture cover term; (a) species detected per location-period by bin, pooled and by habitat: a curve the replicates miss would point to a misspecified (e.g. non-linear) silvopasture term; (b) per species, detection rate in the top bin minus the bottom bin: species responses the shrunk species-level slopes miss; (c) the cells per bin and habitat show where the data support lies
## Bins shared with the ssp_now section
if (!is.null(ssp_cov)) {
  cell_ssp <- ssp_cov[surveyed]
  breaks <- unique(quantile(cell_ssp, seq(0, 1, length.out = N_ssp_bins + 1)))
  cell_bin <- cut(cell_ssp, breaks, include.lowest = TRUE, labels = FALSE)
  bin_labels <- paste0("Q", seq_len(max(cell_bin)))
}
if ("ssp" %in% run_sections && !is.null(ssp_cov)) {
  ## (c) Support: cells per bin and habitat, with the bin's range of the (scaled) covariate
  support_tbl <- tibble(Bin = bin_labels[cell_bin], Habitat = cell_hab, ssp = cell_ssp) %>%
    group_by(Bin) %>% mutate(bin_range = paste0("[", round(min(ssp), 2), ", ", round(max(ssp), 2), "]")) %>%
    count(Bin, bin_range, Habitat) %>% pivot_wider(names_from = Habitat, values_from = n, values_fill = 0)
  print(support_tbl)
  write_csv(support_tbl, out_csv("ssp_support"))
  ## (a) Species detected by bin
  ssp_tbl <- expand_grid(Habitat = habitat_groups, Bin = bin_labels) %>%
    mutate(summary = map2(Habitat, Bin, \(h, b) {
      cells <- in_habitat(h) & bin_labels[cell_bin] == b
      if (sum(cells) < 3) return(NULL)
      bind_cols(tibble(n_locations = sum(cells)), ppc_row(mean(obs_rich[cells]), rowMeans(rep_rich[, cells, drop = FALSE])))
    })) %>%
    unnest(summary) %>%
    round_ppc()
  write_csv(ssp_tbl, out_csv("ssp_bins"))
  print(ssp_tbl, n = Inf)
  ssp_plot <- ssp_tbl %>%
    mutate(Habitat = factor(Habitat, habitat_groups)) %>%
    plot_ppc(Bin, Habitat, y_lab = "Species detected per location (mean)") +
    labs(x = paste(Ssp_term, "quantile bin (low to high)"))
  ggsave(out_fig("ssp_bins"), ssp_plot, width = 6, height = 11, bg = "white")
  print(ssp_plot)
  ## (b) Species top-minus-bottom bin contrast
  top <- cell_bin == max(cell_bin); bottom <- cell_bin == 1
  ssp_species_tbl <- tibble(Species = sp_names) %>%
    mutate(summary = map(seq_along(sp_names), \(i) {
      obs <- mean(obs_cells[i, top]) - mean(obs_cells[i, bottom])
      reps <- rowMeans(matrix(rep_cells[, i, top], nrow = N_draws)) - rowMeans(matrix(rep_cells[, i, bottom], nrow = N_draws))
      ppc_row(obs, reps) %>% mutate(bayes_p = mean(reps > obs) + 0.5 * mean(reps == obs))
    })) %>%
    unnest(summary) %>%
    mutate(extreme = bayes_p < 0.05 | bayes_p > 0.95) %>%
    round_ppc()
  write_csv(ssp_species_tbl, out_csv("ssp_species"))
  cat("Species top-minus-bottom silvopasture-bin contrast: ", sum(ssp_species_tbl$extreme), "of", nrow(ssp_species_tbl), "outside [0.05, 0.95]; observed contrast SD", round(sd(ssp_species_tbl$observed), 3), "vs replicated-median SD", round(sd(ssp_species_tbl$rep_median), 3), "\n")
  ssp_species_tbl %>% filter(extreme) %>% print(n = Inf)
}

# Silvopasture gradient without the spatial factors ----
## Do the spatial factors carry the observed rise in species detected along ring silvopasture (live fences especially)? Species detected per location-period by bin, observed against replicates with and without each species' spatial effect, plus the mean spatial effect (logit, across species) of the bin's locations; a rise the full replicates reproduce but the replicates without the factors do not is carried by the factors, not by the silvopasture slope
if ("ssp_now" %in% run_sections && !is.null(ssp_cov)) {
  ssp_now_tbl <- expand_grid(Habitat = habitat_groups, Bin = bin_labels, Replicate = c("With spatial factors", "Without spatial factors")) %>%
    mutate(summary = pmap(list(Habitat, Bin, Replicate), \(h, b, r) {
      cells <- in_habitat(h) & bin_labels[cell_bin] == b
      if (sum(cells) < 3) return(NULL)
      reps <- if (r == "With spatial factors") rep_rich else rep_rich_now
      bind_cols(tibble(n_locations = sum(cells), spatial_effect = round(mean(cell_lw[, cells]), 3)), ppc_row(mean(obs_rich[cells]), rowMeans(reps[, cells, drop = FALSE])))
    })) %>%
    unnest(summary) %>%
    round_ppc()
  write_csv(ssp_now_tbl, out_csv("ssp_bins_now"))
  print(ssp_now_tbl, n = Inf)
  ssp_now_plot <- ssp_now_tbl %>%
    mutate(Habitat = factor(Habitat, habitat_groups)) %>%
    plot_ppc(Bin, Habitat, facet_cols = "Replicate", y_lab = "Species detected per location (mean)") +
    labs(x = paste(Ssp_term, "quantile bin (low to high)"))
  ggsave(out_fig("ssp_bins_now"), ssp_now_plot, width = 9, height = 11, bg = "white")
  print(ssp_now_plot)
}

# spOccupancy Freeman-Tukey and chi-squared checks ----
## ppcOcc() on the same draws, by location-period (group 1, summed over replicates) and by replicate (group 2, summed over locations); per-species Bayesian p summed over periods (calc_bayes_p_ms)
if ("ppcocc" %in% run_sections) {
  set.seed(Seed + 2)
  gof_tbl <- expand_grid(fit_stat = c("freeman-tukey", "chi-squared"), group = 1:2) %>%
    pmap(\(fit_stat, group) calc_bayes_p_ms(ppcOcc(fit, fit_stat, group))) %>%
    bind_rows()
  write_csv(gof_tbl, out_csv("ppcocc"))
  gof_tbl %>%
    group_by(fit_stat, group) %>%
    summarize(mean_p = round(mean(bayes_p), 3), n_extreme = sum(bayes_p < 0.05 | bayes_p > 0.95), extreme_species = paste(Species[bayes_p < 0.05 | bayes_p > 0.95], collapse = ", "), .groups = "drop") %>%
    print(width = Inf)
}
