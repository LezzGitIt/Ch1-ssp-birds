## Define functions for working with multi-species spOccupancy products
# Extract parameter estimates and estimates of gof (ESS, rhat) from model list

extract_parms <- function(model, spatial = FALSE, ms = FALSE){
  
  beta <- tidyMCMC(model$beta.samples) %>% mutate(parameter = "Beta")
  alpha <- tidyMCMC(model$alpha.samples) %>% mutate(parameter = "Alpha")
  
  theta <- NULL
  if(spatial && !is.null(model$theta.samples)){
    theta <- tidyMCMC(model$theta.samples) %>% mutate(parameter = "Theta")
  }
  
  pars <- bind_rows(beta, alpha, theta)
  
  diag_tbl <- tibble(
    ess = c(model$ESS$beta, model$ESS$alpha, if(spatial) model$ESS$theta else NULL),
    rhat = c(model$rhat$beta, model$rhat$alpha, if(spatial) model$rhat$theta else NULL)
  )
  parms_df <- bind_cols(pars, diag_tbl)
  
  if(ms){
    parms_df <- parms_df %>% mutate(
      Species_num = str_split_i(term, "-", 2),
      Species_num = str_remove(Species_num, "sp"),
      term = str_split_i(term, "-", 1), 
      Species_num = ifelse(term == "phi", paste0("factor", Species_num), Species_num)
    ) %>% relocate(Species_num, .before = term)
  }
  return(parms_df)
}

# Rhat and effective sample size
plot_diagnostics <- function(parms_df){
  parms_df %>%
    ggplot(aes(ess, rhat, color = term, shape = parameter)) +
    geom_point() +
    geom_hline(yintercept = 1.1) +
    geom_vline(xintercept = 100) +
    guides(color = "none")
}

plot_species_diagnostics <- function(parms_df){
  parms_df %>%
    pivot_longer(cols = c(ess, rhat), names_to = "diagnostic") %>%
    ggplot(aes(species_ayerbe, value, color = term, shape = parameter)) +
    geom_point(position = "jitter") +
    facet_wrap(~diagnostic, scales = "free_y") +
    guides(color = "none") +
    theme(axis.text.x = element_text(angle = 60, hjust = 1))
}

## GOF tests
# Run posterior predictive checks in spOccupancy
run_ppc <- function(mod){
  list(
    ppcOcc(mod, "freeman-tukey", 1),
    ppcOcc(mod, "freeman-tukey", 2) 
    #ppcOcc(mod, "chi-squared", 1),
    #ppcOcc(mod, "chi-squared", 2)
  )
}

## Bayesian p-value
# Function taking posterior predictive check object and calculating bayesian p-value
calc_bayes_p <- function(ppc_obj){
  fit_stat <- ppc_obj$fit.stat
  group <- ifelse(ppc_obj$group == 1, "Site", "Replicate")
  
  tot.post <- ppc_obj$n.chains * ppc_obj$n.post
  bayes_p <- sum(ppc_obj$fit.y.rep > ppc_obj$fit.y) / tot.post
  bayes_p <- round(bayes_p, 3)
  tibble(fit_stat, group, bayes_p)
}

# For multi_species objects
calc_bayes_p_ms <- function(ppc_obj){
  tot.post <- ppc_obj$n.chains * ppc_obj$n.post
  # Multi-species multi-season fits return the fit statistic as draws x species x period; sum it over periods so each species gets one Bayesian p-value, as for stacked fits (unsurveyed periods contribute 0 to both)
  if (ppc_obj$class %in% c("tMsPGOcc", "stMsPGOcc", "svcTMsPGOcc")) {
    ppc_obj$fit.y <- apply(ppc_obj$fit.y, c(1, 2), sum)
    ppc_obj$fit.y.rep <- apply(ppc_obj$fit.y.rep, c(1, 2), sum)
  }
  # Generate TF vector for each species (column)
  bayes_p <- colSums(ppc_obj$fit.y.rep > ppc_obj$fit.y) / tot.post
  bayes_p <- round(bayes_p, 3)
  # Create tibble
  fit_stat <- ppc_obj$fit.stat
  Species <- ppc_obj$sp.names
  group <- ifelse(ppc_obj$group == 1, "Site", "Replicate")
  tibble(fit_stat, group, Species, bayes_p)
} 

extract_gof <- function(ppc_list){
  imap(ppc_list, ~ map(.x, calc_bayes_p) %>%
         bind_rows() %>%
         mutate(species_ayerbe = .y)) %>%
    bind_rows()
}

# Visualize
plot_gof <- function(gof_tbl){
  gof_tbl %>%
    ggplot(aes(species_ayerbe, bayes_p, shape = group)) +
    geom_boxplot(position = position_dodge(.7)) +
    geom_point(aes(color = fit_stat), position = position_dodge(.7)) +
    geom_hline(yintercept = c(0.5, 0.1), linetype = "dashed") +
    theme(axis.text.x = element_text(angle = 60, hjust = 1),
          legend.position = "top")
}

## Fit summary
# Path of a fit's summary file (vectorized): <fit folder>/Summaries/<fit name>_summary.rds, so the small summaries sit apart from the ~2 GB fits
fit_summary_path <- function(fit_path) file.path(dirname(fit_path), "Summaries", sub("\\.rds$", "_summary.rds", basename(fit_path)))

## Slim fit
# Path of a fit's slim copy (vectorized): <fit folder>/Slim/<fit name>.rds, under the fit's own name so find_fit(slim_ok = TRUE) can stand it in for the fit
slim_fit_path <- function(fit_path) file.path(dirname(fit_path), "Slim", basename(fit_path))
# Save the fields of a fitted model (object or .rds path) that the marginal-effects figures read (make_marginal_plot(): species names, occupancy and detection coefficient draws and design matrices), plus the chain dimensions, so a fit made on another machine can be plotted without moving the multi-GB fit; species-level latent states (z), spatial effects and loadings are dropped, so NMDS, goodness of fit and the trait models still need the full fit
save_slim_fit <- function(fit, save_path) {
  if (is.character(fit)) fit <- readRDS(fit)
  dir.create(dirname(save_path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(fit[c("sp.names", "beta.samples", "alpha.samples", "X", "X.p", "n.post", "n.chains")], save_path)
  invisible(save_path)
}
# Copy files (paths relative to the project root) into bring_back_dir under the same relative paths, so copying that folder's contents onto another machine's project root puts every file where the scripts look for it; missing files are skipped with a message
copy_to_bring_back <- function(paths, bring_back_dir = "Derived/Remote_transfer/Bring_back") {
  missing <- !file.exists(paths)
  if (any(missing)) message("Not found, not copied: ", paste(paths[missing], collapse = ", "))
  dest <- file.path(bring_back_dir, paths[!missing])
  purrr::walk(unique(dirname(dest)), \(d) dir.create(d, recursive = TRUE, showWarnings = FALSE))
  invisible(file.copy(paths[!missing], dest, overwrite = TRUE, copy.date = TRUE))
}

# Run code while also writing its console output (spOccupancy's batch progress), messages, warnings and errors to a log file, timestamped at start and end, so a remote background job can be followed or checked after the RStudio window or Background Jobs pane is closed (open the log in RStudio or with Get-Content -Wait); output still shows in the console; returns the code's value
with_job_log <- function(code, log_path) {
  dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
  log_con <- file(log_path, open = "a")
  stamp <- \(text) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), text, "\n", file = log_con)
  sink(log_con, split = TRUE)
  on.exit({ sink(); stamp("Ended"); close(log_con) }, add = TRUE)
  stamp(paste("Started in process", Sys.getpid()))
  withCallingHandlers(code,
    message = \(m) cat(conditionMessage(m), file = log_con),
    warning = \(w) stamp(paste("Warning:", conditionMessage(w))),
    error = \(e) stamp(paste("Error:", conditionMessage(e))))
}

# Condense a fitted multi-species model (object or .rds path) into a small list holding everything the model log (spOcc_model_notes.xlsx) records, plus the community-level draws, so a fit made on another machine can be logged and its community effects explored without moving the multi-GB fit; saved as an .rds when save_path is given (default for a path input: the fit's name with a _summary suffix)
# gof_draws: number of posterior draws the goodness-of-fit check uses, drawn at random (gof_seed) from all chains; NULL uses every draw
summarize_fit <- function(fit, save_path = NULL, gof = FALSE, gof_draws = 200, gof_seed = 1){
  if (is.character(fit)) {
    if (is.null(save_path)) save_path <- fit_summary_path(fit)
    fit_file <- basename(fit)
    fit <- readRDS(fit)
  } else {
    fit_file <- if (is.null(save_path)) NA_character_ else sub("_summary\\.rds$", ".rds", basename(save_path))
  }
  # Posterior median and 95% CrI of every column of a sample matrix
  post_quantiles <- function(samples) if (is.null(samples)) NULL else apply(as.matrix(samples), 2, stats::quantile, c(.5, .025, .975))
  # Posterior median within each chain, to spot a chain stuck in a different mode
  chain <- rep(seq_len(fit$n.chains), each = fit$n.post)
  chain_medians <- function(samples) if (is.null(samples)) NULL else t(sapply(seq_len(fit$n.chains), function(k) apply(as.matrix(samples)[chain == k, , drop = FALSE], 2, stats::median)))
  # Convergence: the share of species-level and spatial parameters with Rhat > 1.1 or ESS < 100 is the log's Percent 'problematic'; loadings (lambda) and spatial effects (w) are excluded from the minimum ESS
  ess_all <- unlist(fit$ESS[setdiff(names(fit$ESS), c("lambda", "w"))])
  rhat_param <- c(fit$rhat$beta, fit$rhat$alpha, fit$rhat$theta)
  ess_param <- c(fit$ESS$beta, fit$ESS$alpha, fit$ESS$theta)
  rhat_comm <- c(fit$rhat$beta.comm, fit$rhat$tau.sq.beta, fit$rhat$alpha.comm, fit$rhat$tau.sq.alpha)
  # Multi-season fits return WAIC per species; sum it to the community total
  waic <- spOccupancy::waicOcc(fit)
  if (!is.null(dim(waic))) waic <- colSums(waic[, c("elpd", "pD", "WAIC")])
  # Loadings with each factor's chains sign-aligned to chain 1: a factor's sign is pinned only by its anchor's fixed loading of 1, so when the anchor loads weakly a chain can settle in the mirror-image mode (the spatial factor and every free loading negated), which leaves the other species' predictions unchanged but makes pooled loading CrIs span 0 and the loadings look empty (278-species factor screen, 2026-11-26); a chain's free loadings on a factor are negated when their chain means correlate negatively with chain 1's, and the negated chains are listed in loadings_by_factor
  if (!is.null(fit$lambda.samples)) {
    lambda <- as.matrix(fit$lambda.samples)
    lambda_factor <- rep(rep(seq_len(fit$q), each = dim(fit$y)[1]), length.out = ncol(lambda))
    lambda_free <- apply(lambda, 2, stats::sd) > 0
    mirrored_chains <- lapply(seq_len(fit$q), function(f) {
      cols <- which(lambda_factor == f & lambda_free)
      if (fit$n.chains < 2 || length(cols) < 3) return(integer(0))
      ref <- colMeans(lambda[chain == 1, cols, drop = FALSE])
      Filter(function(k) stats::cor(ref, colMeans(lambda[chain == k, cols, drop = FALSE])) < 0, 2:fit$n.chains)
    })
    for (f in seq_len(fit$q)) for (k in mirrored_chains[[f]]) {
      cols <- which(lambda_factor == f & lambda_free)
      lambda[chain == k, cols] <- -lambda[chain == k, cols]
    }
    lambda_chains <- coda::mcmc.list(lapply(seq_len(fit$n.chains), function(k) coda::mcmc(lambda[chain == k, lambda_free, drop = FALSE])))
    lambda_ess <- coda::effectiveSize(lambda_chains)
    lambda_rhat <- if (fit$n.chains > 1) coda::gelman.diag(lambda_chains, autoburnin = FALSE, multivariate = FALSE)$psrf[, 1] else rep(NA_real_, sum(lambda_free))
  }
  git_commit <- tryCatch(system("git rev-parse --short HEAD", intern = TRUE, ignore.stderr = TRUE), error = function(e) NA_character_, warning = function(w) NA_character_)
  out <- list(
    file = fit_file, class = class(fit), date = Sys.Date(),
    machine = paste(Sys.info()[c("sysname", "nodename")], collapse = " "), git_commit = git_commit, spOccupancy_version = as.character(utils::packageVersion("spOccupancy")),
    n_species = dim(fit$y)[1], n_sites = dim(fit$y)[2], n_periods = if (length(dim(fit$y)) == 4) dim(fit$y)[3] else NA,
    occ_terms = colnames(fit$beta.comm.samples), det_terms = colnames(fit$alpha.comm.samples),
    occ_re = colnames(fit$sigma.sq.psi.samples), det_re = colnames(fit$sigma.sq.p.samples),
    mcmc = c(n.samples = fit$n.samples, n.burn = fit$n.burn, n.thin = fit$n.thin, n.chains = fit$n.chains, n.post = fit$n.post),
    run_time_hrs = unname(fit$run.time["elapsed"]) / 3600,
    quantiles = list(beta.comm = post_quantiles(fit$beta.comm.samples), tau.sq.beta = post_quantiles(fit$tau.sq.beta.samples), alpha.comm = post_quantiles(fit$alpha.comm.samples), tau.sq.alpha = post_quantiles(fit$tau.sq.alpha.samples), sigma.sq.psi = post_quantiles(fit$sigma.sq.psi.samples), sigma.sq.p = post_quantiles(fit$sigma.sq.p.samples), theta = post_quantiles(fit$theta.samples)),
    prob_positive = list(beta.comm = colMeans(as.matrix(fit$beta.comm.samples) > 0), alpha.comm = colMeans(as.matrix(fit$alpha.comm.samples) > 0)),
    # Community-level draws (a few thousand numbers each) for contrasts, slopes within each habitat and marginal effects without the full fit
    draws = list(beta.comm = as.matrix(fit$beta.comm.samples), tau.sq.beta = as.matrix(fit$tau.sq.beta.samples), alpha.comm = as.matrix(fit$alpha.comm.samples), tau.sq.alpha = as.matrix(fit$tau.sq.alpha.samples), sigma.sq.psi = if (is.null(fit$sigma.sq.psi.samples)) NULL else as.matrix(fit$sigma.sq.psi.samples), sigma.sq.p = if (is.null(fit$sigma.sq.p.samples)) NULL else as.matrix(fit$sigma.sq.p.samples), theta = if (is.null(fit$theta.samples)) NULL else as.matrix(fit$theta.samples)),
    rhat = fit$rhat[intersect(c("beta.comm", "tau.sq.beta", "alpha.comm", "tau.sq.alpha", "sigma.sq.psi", "sigma.sq.p", "theta"), names(fit$rhat))],
    ess = fit$ESS[intersect(c("beta.comm", "tau.sq.beta", "alpha.comm", "tau.sq.alpha", "sigma.sq.psi", "sigma.sq.p", "theta"), names(fit$ESS))],
    min_ess = ess_all[which.min(ess_all)],
    loadings_median_ess = if (is.null(fit$lambda.samples)) NA else stats::median(lambda_ess),
    percent_problematic = 100 * mean(rhat_param > 1.1 | ess_param < 100),
    n_comm_rhat_gt_1.1 = sum(rhat_comm > 1.1), max_comm_rhat = max(rhat_comm),
    n_beta_rhat_gt_1.1 = sum(fit$rhat$beta > 1.1), n_beta = length(fit$rhat$beta), max_beta_rhat = max(fit$rhat$beta),
    # Species-level coefficients (occupancy and detection) above Rhat 1.1, named term-species and sorted worst first
    species_rhat_gt_1.1 = sort(stats::setNames(c(fit$rhat$beta, fit$rhat$alpha), c(colnames(fit$beta.samples), colnames(fit$alpha.samples)))[c(fit$rhat$beta, fit$rhat$alpha) > 1.1], decreasing = TRUE),
    # Per spatial factor, on the sign-aligned loadings: the chains negated to align them, share of species whose loading CrI excludes 0, mean absolute loading, median loading ESS and Rhat; a last factor with few non-zero loadings suggests enough factors, one still loading on many species suggests more are needed. Loadings are ordered species within factor; the fixed loadings (1 on the diagonal, 0 above it) are excluded. With 3+ factors the extra factors can also rotate among themselves across chains, which sign alignment does not undo, so empty-looking extra factors are worth a rotation check before being called empty
    loadings_by_factor = if (is.null(fit$lambda.samples)) NULL else {
      lambda_ci <- apply(lambda, 2, stats::quantile, c(.025, .5, .975))
      free_factor <- lambda_factor[lambda_free]
      data.frame(factor = seq_len(fit$q),
                 n_free = as.vector(tapply(lambda_free, lambda_factor, sum)),
                 mirrored_chains = vapply(mirrored_chains, paste, character(1), collapse = ","),
                 share_ci_excl_0 = as.vector(tapply((lambda_ci[1, ] > 0 | lambda_ci[3, ] < 0)[lambda_free], free_factor, mean)),
                 mean_abs_loading = as.vector(tapply(abs(lambda_ci[2, ])[lambda_free], free_factor, mean)),
                 median_ess = as.vector(tapply(lambda_ess, free_factor, stats::median)),
                 median_rhat = as.vector(tapply(lambda_rhat, free_factor, stats::median)))
    },
    mean_geweke = if (is.null(fit$lambda.samples)) NA else mean(abs(coda::geweke.diag(coda::as.mcmc(lambda[, lambda_free, drop = FALSE]))$z), na.rm = TRUE),
    waic = waic,
    chain_medians = list(beta.comm = chain_medians(fit$beta.comm.samples), tau.sq.beta = chain_medians(fit$tau.sq.beta.samples), sigma.sq.psi = chain_medians(fit$sigma.sq.psi.samples))
  )
  # Goodness of fit (slow: posterior predictive replicates of every species x site); the log's Site_bayes_p / Rep_bayes_p are the means of the species p-values
  if (gof) {
    # Cap the draws by subsetting every *.samples element with the same draw indices, so each kept draw stays a joint draw (latent occupancy, detection coefficients, random effects); the fit is then treated as one chain of gof_draws
    n_total <- fit$n.post * fit$n.chains
    if (!is.null(gof_draws) && gof_draws < n_total) {
      set.seed(gof_seed)
      keep <- sort(sample.int(n_total, gof_draws))
      for (el in grep("\\.samples$", names(fit), value = TRUE)) {
        x <- fit[[el]]
        # Skip settings that share the suffix (n.samples) and anything not stored draws-first
        if (is.null(dim(x)) || dim(x)[1] != n_total) next
        fit[[el]] <- if (length(dim(x)) == 2) coda::mcmc(x[keep, , drop = FALSE]) else do.call(`[`, c(list(x, keep), rep(list(TRUE), length(dim(x)) - 1), drop = FALSE))
      }
      fit$n.post <- gof_draws
      fit$n.chains <- 1
    }
    out$gof_draws <- fit$n.post * fit$n.chains
    gof_tbl <- dplyr::bind_rows(lapply(run_ppc(fit), calc_bayes_p_ms))
    out$gof_species <- gof_tbl
    out$gof_mean <- tapply(gof_tbl$bayes_p, gof_tbl$group, mean)
  }
  if (!is.null(save_path)) {
    dir.create(dirname(save_path), recursive = TRUE, showWarnings = FALSE)
    saveRDS(out, save_path)
    cat("Saved fit summary", save_path, "\n")
  }
  out
}

## Fit lookup
# Current fits of each species set, read by the downstream scripts: the input tag of the stacked and multi-season lists, the suffix spOccupancy_temporal.R adds to the fit names, and the silvopasture cover term in the formulas. 97: the fits on the land cover as corrected on 2026-11-27; 271: the inputs with the Unillanos distance fix, the ring silvopasture cover and the inverse-gamma(1, 0.1) variance priors. Update a set's entry when it is refit
current_fits <- list(
  `97` = list(data_tag = "lc2711", fit_suffix = "", ssp_cov = "Ssp_cw"),
  `271` = list(data_tag = "dat0212", fit_suffix = "_ring_pr", ssp_cov = "Ssp_cw_ring")
)
# Path of the one saved fit named Occ_mod_<n_species>spp_<fit_tag>_<date>.rds in fit_dir, so a script can name a fit by species set and model without knowing the date it was fitted on (e.g. a fit made on another machine); stops if there is none or more than one, rather than picking the newest
# slim_ok: where the full fit is not in fit_dir, use its slim copy (save_slim_fit()) instead, for scripts that read only the fields the slim copy keeps
find_fit <- function(n_species, fit_tag, fit_dir = "Derived/Rdata/Model_output/Temporal", slim_ok = FALSE) {
  pattern <- paste0("^Occ_mod_", n_species, "spp_", fit_tag, "_\\d{4}-\\d{2}-\\d{2}\\.rds$")
  fits <- list.files(fit_dir, pattern = pattern, full.names = TRUE)
  if (slim_ok && length(fits) == 0) fits <- list.files(file.path(fit_dir, "Slim"), pattern = pattern, full.names = TRUE)
  if (length(fits) != 1) stop(length(fits), " fits match Occ_mod_", n_species, "spp_", fit_tag, "_<date>.rds in ", fit_dir, if (length(fits) > 1) paste0(": ", paste(basename(fits), collapse = ", ")))
  fits
}

## Multi-season fitting
# Fill the unsurveyed cells (NA) of a site x period covariate matrix with the location's value from its nearest surveyed period, ties going to the earlier period
fill_nearest_period <- function(m) {
  t(apply(m, 1, function(r) { obs <- which(!is.na(r)); r[sapply(seq_along(r), function(t) obs[which.min(abs(obs - t))])] }))
}

# Lay out one value per surveyed location-period as the site x period matrix of a multi-season data list, then fill the unsurveyed cells: "nearest" with the location's value from its nearest surveyed period (time-varying site covariates), "period_mean" with the mean of the period (covariates that describe the period, e.g. survey date)
site_period_matrix <- function(value, site, period, site_levels, time_levels, fill = c("nearest", "period_mean")) {
  fill <- match.arg(fill)
  cell <- cbind(match(site, site_levels), match(period, time_levels))
  stopifnot(!anyNA(cell), !anyDuplicated(cell))
  m <- matrix(NA_real_, length(site_levels), length(time_levels), dimnames = list(site_levels, time_levels))
  m[cell] <- value
  if (fill == "nearest") return(fill_nearest_period(m))
  ifelse(is.na(m), matrix(colMeans(m, na.rm = TRUE), nrow(m), ncol(m), byrow = TRUE), m)
}

# Mean survey date (decimal years) of each location-period, from a visit-level table with a Date column; occupancy covariates must be constant within a location-period, hence the mean
survey_dates <- function(event_covs, by = c("Id_survey", "Year_grp", "Season")) {
  dplyr::summarise(event_covs, Survey_date = lubridate::decimal_date(mean(as.Date(Date))), .by = dplyr::all_of(by))
}

# Hinge coding of distance to the forest edge: dist_m is signed distance in metres (negative inside forest), is_forest whether each point is a forest point (same shape); returns Dist_open (distance outside forest, 0 at forest points) and Dist_inside (depth inside forest, 0 at pasture and silvopasture points)
# Assigned by habitat rather than by sign and clipped at 0, because forest points up to 40 m outside the mapped edge and silvopasture points up to 7 m inside it are digitising tolerance; divided by dist_sd without centring, so 0 stays 'at the edge'
hinge_distance <- function(dist_m, is_forest, dist_sd) {
  list(Dist_open = ifelse(is_forest, 0, pmax(dist_m, 0)) / dist_sd, Dist_inside = ifelse(is_forest, pmax(-dist_m, 0), 0) / dist_sd)
}

# Forest's reference depth for habitat contrasts on hinge-coded fits: median depth inside forest (m) over the distinct forest location-year-groups, so a location surveyed in several seasons of one year-group counts once; dist_m, is_forest, location and year_grp are aligned vectors (dist_m signed as in hinge_distance())
forest_reference_depth <- function(dist_m, is_forest, location, year_grp) {
  depth_m <- pmax(-dist_m[is_forest], 0)
  stats::median(depth_m[!duplicated(data.frame(location[is_forest], year_grp[is_forest], depth_m))])
}

# Habitat subtype (Habitat_sub, e.g. the silvopasture type or the forest type) of each survey ID, from the wrangling repo's site table, keyed by location code, which the landscape-metrics table maps from survey IDs
habitat_subtype <- function(id_survey, lsm_path, site_covs_path) {
  location_codes <- dplyr::distinct(readr::read_csv(lsm_path, show_col_types = FALSE), Id_survey = as.character(Id_survey), Id_survey_no_dc)
  types <- dplyr::distinct(readr::read_csv(site_covs_path, show_col_types = FALSE), Id_survey_no_dc, Habitat_sub)
  dplyr::tibble(Id_survey = as.character(id_survey)) |>
    dplyr::left_join(location_codes, by = "Id_survey", relationship = "many-to-one") |>
    dplyr::left_join(types, by = "Id_survey_no_dc", relationship = "many-to-one") |>
    dplyr::pull(Habitat_sub)
}

# Riparian forest indicator: 1 at forest points whose site-table forest type is riparian ('Ripario'), 0 elsewhere; habitat and id_survey as in split_ssp()
riparian_forest <- function(habitat, id_survey, lsm_path, site_covs_path) {
  as.numeric(habitat == "Bosque" & habitat_subtype(id_survey, lsm_path, site_covs_path) %in% "Ripario")
}

# Habitat with silvopasture split into its two types, live fence and dispersed trees: habitat holds the Habitat labels (Pastizales / Ssp / Bosque) and id_survey the survey ID of each element (same length, e.g. the rows of a stacked data list); returns a factor with levels Pastizales, Live_fence, Dispersed_trees, Bosque
# Each silvopasture point's type (Habitat_sub) comes from the wrangling repo's site table, keyed by location code, which the landscape-metrics table maps from survey IDs
split_ssp <- function(habitat, id_survey, lsm_path, site_covs_path) {
  habitat_sub <- habitat_subtype(id_survey, lsm_path, site_covs_path)
  out <- factor(dplyr::case_when(habitat != "Ssp" ~ as.character(habitat), habitat_sub == "Cerca viva" ~ "Live_fence", habitat_sub == "Arboles dispersos" ~ "Dispersed_trees"), levels = c("Pastizales", "Live_fence", "Dispersed_trees", "Bosque"))
  stopifnot(!anyNA(out))
  out
}

# Fit one multi-season multi-species occupancy model (spOccupancy::svcTMsPGOcc with a spatially varying intercept only, or spOccupancy::tMsPGOcc when spatial = FALSE) and save it with a fit summary beside it; each call is independent, so a crashed or cached fit never affects another
# settings: list with det.formula, priors, n.neighbors, n.factors, batch.length, ar1, mcmc (list of n.batch, n.burn, n.thin, n.chains), out_dir and optionally seed; mcmc, n_factors and seed override the settings for one call; seed is passed to set.seed() before sampling (NULL leaves the random state alone); inits is a list of extra starting values added to the z starting values, e.g. list(lambda = list(<species x factor matrix>)) to start the loadings from an earlier fit (spOccupancy uses the same loadings start in every chain, and redraws the other parameters' starts for chains 2+)
fit_temporal <- function(data, occ.formula, tag, settings, mcmc = settings$mcmc, n_factors = settings$n.factors, seed = settings$seed, inits = NULL, spatial = TRUE, smoke = FALSE) {
  # Latent occurrence starting values from the vignette: 1 where the species was detected in that site x period, else 0
  z.inits <- apply(data$y, c(1, 2, 3), function(a) as.numeric(sum(a, na.rm = TRUE) > 0))
  len <- if (smoke) list(n.batch = 10, n.burn = 0, n.thin = 1, n.chains = 1) else mcmc
  save_path <- file.path(settings$out_dir, paste0("Occ_mod_", dim(data$y)[1], "spp_", tag, "_", Sys.Date(), ".rds"))
  if (!smoke && file.exists(save_path)) stop("'", save_path, "' already exists")
  # Create the output folder up front so a long fit never fails at the save step on a fresh machine
  dir.create(dirname(save_path), recursive = TRUE, showWarnings = FALSE)
  cat("Started", tag, format(Sys.time()), if (!is.null(seed)) paste("| seed", seed), if (length(inits)) paste("| inits:", paste(names(inits), collapse = ", ")), "\n")
  start <- Sys.time()
  if (!is.null(seed)) set.seed(seed)
  mod <- if (spatial) {
    spOccupancy::svcTMsPGOcc(occ.formula = occ.formula, det.formula = settings$det.formula, data = data, inits = c(list(z = z.inits), inits), priors = settings$priors, tuning = list(phi = 2), svc.cols = 1, cov.model = "exponential", NNGP = TRUE, n.neighbors = settings$n.neighbors, n.factors = n_factors, n.batch = len$n.batch, batch.length = settings$batch.length, accept.rate = 0.43, ar1 = settings$ar1, n.omp.threads = 1, verbose = TRUE, n.report = 100, n.burn = len$n.burn, n.thin = len$n.thin, n.chains = len$n.chains)
  } else {
    # tMsPGOcc takes no range.ind (and refuses a location whose visits are all missing, so out-of-range cells cannot be masked), so the fit is not range-clipped: a species' non-detections outside its range enter as data; the spatial-process prior (phi.unif) does not apply
    spOccupancy::tMsPGOcc(occ.formula = occ.formula, det.formula = settings$det.formula, data = data[c("y", "occ.covs", "det.covs")], inits = c(list(z = z.inits), inits), priors = settings$priors[names(settings$priors) != "phi.unif"], n.batch = len$n.batch, batch.length = settings$batch.length, accept.rate = 0.43, ar1 = settings$ar1, n.omp.threads = 1, verbose = TRUE, n.report = 100, n.burn = len$n.burn, n.thin = len$n.thin, n.chains = len$n.chains)
  }
  cat("Finished", tag, format(Sys.time()), "| wall", format(Sys.time() - start), "\n")
  if (!smoke) {
    saveRDS(mod, save_path); cat("SAVED", save_path, "\n")
    # Small summary in the Summaries/ subfolder for the model log, so a fit from another machine can be logged without copying it; an error here must not stop the sections still to run
    tryCatch(summarize_fit(mod, fit_summary_path(save_path)), error = function(e) message("Fit summary failed: ", conditionMessage(e)))
    tryCatch(save_slim_fit(mod, slim_fit_path(save_path)), error = function(e) message("Slim fit failed: ", conditionMessage(e)))
  }
  mod
}

plot_parm_estimates <- function(parms_df, ms = FALSE){
  parms_df <- parms_df %>%
    mutate(UCL = estimate + 1.96 * std.error,
           LCL = estimate - 1.96 * std.error)
  p <- ggplot(data = parms_df, aes(x = species_ayerbe, y = estimate, color = term))
  if(ms){ 
    p <- ggplot(data = parms_df, aes(x = Species, y = estimate, color = term))
  }
  p + geom_point(position = position_dodge(.7)) +
    geom_errorbar(position = position_dodge(.7), aes(ymin = LCL, ymax = UCL)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    theme(axis.text.x = element_text(angle = 60, hjust = 1), 
          legend.position = "top") 
}

# Translate spOccupancy coefficient names (e.g. "HabitatSsp:Dist_forest") into readable labels, looking up each part of an interaction in a named vector of term labels; parts missing from the lookup keep their model name
label_params <- function(param, term_labels){
  purrr::map_chr(param, \(name){
    terms <- stringr::str_split_1(name, ":")
    labels <- dplyr::coalesce(unname(term_labels[terms]), terms)
    paste(labels, collapse = " × ")
  })
}

# Species-level occupancy coefficients against the community distribution they are drawn from: for each term, a histogram of the species' posterior medians (beta.samples) with the community normal N(mu, tau^2) overlaid, using the posterior medians of beta.comm and tau.sq.beta. The histogram is narrower than the curve because each species' estimate is shrunk toward mu (most for species with little data); tau^2 is the model's estimate of the true spread
plot_species_coefs <- function(model, terms = NULL, term_labels = NULL){
  spp_tbl <- tibble::tibble(
    name = colnames(model$beta.samples),
    estimate = apply(model$beta.samples, 2, stats::median)
  ) %>%
    dplyr::mutate(
      term = stringr::str_remove(name, "-[^-]+$"), # species names contain no "-", so the last "-" separates term and species
      Species = stringr::str_extract(name, "[^-]+$")
    )
  comm_tbl <- tibble::tibble(
    term = colnames(model$beta.comm.samples),
    mu = apply(model$beta.comm.samples, 2, stats::median),
    tau = sqrt(apply(model$tau.sq.beta.samples, 2, stats::median))
  )
  if(!is.null(terms)){
    spp_tbl <- dplyr::filter(spp_tbl, term %in% terms)
    comm_tbl <- dplyr::filter(comm_tbl, term %in% terms)
  }
  # Normal curve over mu +/- 3 tau for each term
  curve_tbl <- comm_tbl %>%
    dplyr::reframe(x = seq(mu - 3 * tau, mu + 3 * tau, length.out = 200), density = stats::dnorm(x, mu, tau), .by = term)
  # Facet labels carry the community mean and SD, so the plot can be read against summary(model)
  facet_labels <- comm_tbl %>%
    dplyr::mutate(
      label = if(is.null(term_labels)) term else label_params(term, term_labels),
      label = sprintf("%s\nmu = %.2f, tau = %.2f", label, mu, tau)
    ) %>%
    dplyr::select(term, label) %>%
    tibble::deframe()
  ggplot2::ggplot(spp_tbl, ggplot2::aes(x = estimate)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)), bins = 25, fill = "grey75", color = "white") +
    ggplot2::geom_line(data = curve_tbl, ggplot2::aes(x = x, y = density), color = "#2a78d6", linewidth = 0.8) +
    ggplot2::geom_vline(data = comm_tbl, ggplot2::aes(xintercept = mu), color = "#2a78d6") +
    ggplot2::facet_wrap(~ term, scales = "free", labeller = ggplot2::as_labeller(facet_labels)) +
    ggplot2::labs(x = "Coefficient (logit scale)", y = "Density", caption = "Bars: species posterior medians. Blue: community distribution N(mu, tau^2) and its mean") +
    ggplot2::theme_bw()
}

# Posterior samples behind the random intercepts of one process ("occupancy" or "detection"): the species x level deviations (beta.star / alpha.star), the community-level coefficients (beta.comm / alpha.comm) and the random-effect variances (sigma.sq.psi / sigma.sq.p)
re_samples <- function(model, process = c("occupancy", "detection")){
  process <- match.arg(process)
  if(process == "occupancy"){
    list(star = model$beta.star.samples, comm = model$beta.comm.samples, sigma_sq = model$sigma.sq.psi.samples)
  } else {
    list(star = model$alpha.star.samples, comm = model$alpha.comm.samples, sigma_sq = model$sigma.sq.p.samples)
  }
}

# Readable labels for the collector-team random-effect levels, from the lookup that 01_Wrangling_ms.R writes next to each data list (<list>_collector_teams.csv): a named vector, names = Collector_team_num, values = team plus survey years, e.g. "Gaica distancia 1 (2019)", with the observers (Registered_by) on a second line when include_observers = TRUE
collector_team_labels <- function(lookup_path, include_observers = TRUE){
  lookup <- readr::read_csv(lookup_path, col_types = readr::cols(.default = "c"))
  labels <- sprintf("%s (20%s)", stringr::str_replace(lookup$Collector_team, "(\\D)(\\d+)$", "\\1 \\2"), lookup$Year_grp)
  if(include_observers){
    labels <- dplyr::if_else(is.na(lookup$Registered_by), labels, paste0(labels, "\n", lookup$Registered_by))
  }
  stats::setNames(labels, lookup$Collector_team_num)
}

# Species-specific random intercepts for one grouping variable: each grey point is one species' posterior median deviation for one group level, the black point is the mean across species for that level, and the dashed lines mark +/- 1.96 SD of the fitted random-effect distribution N(0, sigma^2). Each species' deviations are drawn independently, so the mean across species is pulled toward 0 by the model's structure (prior SD about sigma / sqrt(number of species)); a shift shared by all species at one level has no parameter of its own. Optional level_labels (named by level, e.g. from collector_team_labels()) replaces the level numbers on the axis
plot_re_species <- function(model, group, process = c("occupancy", "detection"), level_labels = NULL){
  process <- match.arg(process)
  samples <- re_samples(model, process)
  re_tbl <- tibble::tibble(
    name = colnames(samples$star),
    deviation = apply(samples$star, 2, stats::median)
  ) %>%
    tidyr::separate_wider_regex(name, c(Group = "[^-]+", "-", Level = "[^-]+", "-", Species = "[^-]+")) %>%
    dplyr::filter(Group == group) %>%
    dplyr::mutate(
      Level = if(is.null(level_labels)) Level else dplyr::coalesce(unname(level_labels[Level]), Level),
      Level = forcats::fct_reorder(Level, deviation, .fun = mean)
    )
  re_sd <- sqrt(stats::median(samples$sigma_sq[, group]))
  ggplot2::ggplot(re_tbl, ggplot2::aes(x = deviation, y = Level)) +
    ggplot2::geom_vline(xintercept = 0, color = "grey60") +
    ggplot2::geom_vline(xintercept = c(-1.96, 1.96) * re_sd, linetype = "dashed", color = "grey60") +
    ggplot2::geom_jitter(height = 0.15, width = 0, alpha = 0.35, size = 1, color = "grey40") +
    ggplot2::stat_summary(fun = mean, geom = "point", size = 3, color = "black") +
    ggplot2::labs(
      x = sprintf("Species-specific deviation from the species %s intercept (logit scale)", process), y = group,
      caption = sprintf("Grey: one point per species. Black: mean across species. Dashed: +/- 1.96 SD of N(0, sigma^2), sigma = %.2f", re_sd)
    ) +
    ggplot2::theme_bw()
}

# Community-level intercept for each level of one grouping variable, against the global community intercept: within each posterior draw, a level's intercept is the community mean intercept plus the mean of the species deviations for that level, so the intervals carry posterior uncertainty. Dotted lines mark the global mean +/- sigma, the SD of the species x level deviations, for scale. Optional group_sizes (named by level) adds the number of sites or surveys per level to the axis labels, and optional level_labels (named by level, e.g. from collector_team_labels()) replaces the level numbers
plot_re_level_means <- function(model, group, process = c("occupancy", "detection"), group_sizes = NULL, level_labels = NULL, ci_level = 0.95){
  process <- match.arg(process)
  samples <- re_samples(model, process)
  probs <- c((1 - ci_level) / 2, 0.5, 1 - (1 - ci_level) / 2)
  mu_draws <- samples$comm[, "(Intercept)"]
  star_names <- colnames(samples$star)
  star_group <- stringr::str_split_i(star_names, "-", 1)
  star_level <- stringr::str_split_i(star_names, "-", 2)
  levels_k <- unique(star_level[star_group == group])
  level_tbl <- purrr::map(levels_k, \(k){
    level_draws <- mu_draws + rowMeans(samples$star[, star_group == group & star_level == k, drop = FALSE])
    q <- stats::quantile(level_draws, probs)
    tibble::tibble(Level = k, low = q[[1]], median = q[[2]], high = q[[3]])
  }) %>%
    purrr::list_rbind()
  # Labels and sizes are both looked up by the raw level number
  level_tbl <- level_tbl %>%
    dplyr::mutate(
      Label = if(is.null(level_labels)) Level else dplyr::coalesce(unname(level_labels[Level]), Level),
      Label = if(is.null(group_sizes)) Label else sprintf("%s (n = %s)", Label, group_sizes[Level]),
      Level = forcats::fct_reorder(Label, median)
    )
  mu_q <- stats::quantile(mu_draws, probs)
  re_sd <- sqrt(stats::median(samples$sigma_sq[, group]))
  ggplot2::ggplot(level_tbl, ggplot2::aes(x = median, y = Level)) +
    ggplot2::annotate("rect", xmin = mu_q[[1]], xmax = mu_q[[3]], ymin = -Inf, ymax = Inf, fill = "#2a78d6", alpha = 0.15) +
    ggplot2::geom_vline(xintercept = mu_q[[2]], color = "#2a78d6") +
    ggplot2::geom_vline(xintercept = mu_q[[2]] + c(-1, 1) * re_sd, linetype = "dotted", color = "grey50") +
    ggplot2::geom_pointrange(ggplot2::aes(xmin = low, xmax = high)) +
    ggplot2::labs(
      x = sprintf("Community %s intercept (logit scale)", process), y = group,
      caption = sprintf("Points: mean intercept across species per level, %g%% CrI. Blue: global mean and CrI. Dotted: global mean +/- sigma (%.2f)", 100 * ci_level, re_sd)
    ) +
    ggplot2::theme_bw()
}

# Landscape metrics (Dist_forest, ssp, te) per point and year, written by 00b_LSM.R in the sibling Farm_diversity repo
read_lsm <- function(lsm_path = "../Farm_diversity/Derived/Excels/Event_covs_lsm.csv"){
  readr::read_csv(lsm_path, show_col_types = FALSE) %>%
    dplyr::distinct(Id_survey, Year, Dist_forest, ssp, te)
}

# Inputs of the grid's land-cover classifier on a common 0-1 scale, from a table of 50 m disc or grid-cell shares (percent, columns ending in _50) and centre distances (m): intensive silvopasture (Iss_50) folded into the dispersed-tree stand shares at iss_canopy_weight canopy, shares as proportions, distances to the nearest live fence, dispersed-tree stand and forest edge as proximities exp(-distance / prox_scale_m) (forest proximity 1 inside forest), depth inside forest per 100 m; returns the matrix of the requested features
classifier_inputs <- function(data, features, iss_canopy_weight, prox_scale_m) {
  data |>
    dplyr::mutate(Dt_area_50 = Dt_area_50 + Iss_50, Dt_cw_50 = Dt_cw_50 + iss_canopy_weight * Iss_50, dplyr::across(dplyr::ends_with("_50"), \(x) x / 100),
                  Prox_lf = exp(-Dist_lf / prox_scale_m), Prox_dt = exp(-Dist_dt / prox_scale_m), Prox_forest = exp(-pmax(Dist_forest, 0) / prox_scale_m), Forest_depth = pmax(-Dist_forest, 0) / 100) |>
    dplyr::select(dplyr::all_of(features)) |>
    as.matrix()
}

## Marginal effects
# Fallback for a missing (NA) lookup value
`%|%` <- function(a, b) if (is.na(a)) b else unname(a)

# Covariate names in a formula term or design-matrix column name (e.g. "I(Pc_start^2)" gives "Pc_start")
extract_vars <- function(term) {
  setdiff(str_extract_all(term, "[A-Za-z][A-Za-z0-9_.]*")[[1]], c("I", "scale", "log", "exp", "sqrt"))
}

# One figure: predictions from one fitted model along focal_cont (by focal_cat), axes in original units, saved to out_dir and printed; occ_mod is a fit or the path to one (pass the fit to draw several figures from one load), covs and scaling come from the data list it was fitted to, settings from the calling script's configuration; works for multi-species fits and for single-species fits (coefficients without a species suffix)
make_marginal_plot <- function(occ_mod, model_tag, focal_cont, focal_cat, covs, scaling, response, settings, out_dir) {
  Occ_mod <- if (is.character(occ_mod)) readRDS(occ_mod) else occ_mod
  rm(occ_mod)
  # A single-species fit has no species names; its one "species" takes the model tag
  sp_names <- Occ_mod$sp.names %||% model_tag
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
  # Optionally, one non-focal categorical covariate (settings$marginalize_cat, e.g. Habitat_split) is averaged over instead of held: predictions at each of its observed levels, weighted by the level's share of the data rows (surveyed location-periods), so the curve is the expected value at an average surveyed location; it then does not restrict the range of focal_cont
  marg <- settings$marginalize_cat
  if (!is.null(marg) && (marg %in% c(focal_cont, focal_cat) || !marg %in% model_vars)) stop("marginalize_cat '", marg, "' must be a model covariate that is not a focal variable")
  # Every other model variable is held at its fixed_vals value, else its mean (numeric), reference level (factor) or most common value
  held <- map(set_names(setdiff(model_vars, c(focal_cont, focal_cat, marg))), \(v) {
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
  } else if (is.null(focal_cat) && !is.null(marg) && isTRUE(settings$marginalize_shared_range)) {
    # Averaged curve only over the focal range every level of the marginalized covariate spans, so no level's prediction is extrapolated beyond its observed values
    ranges <- map(split(covs[[focal_cont]][in_held], as.character(covs[[marg]])[in_held]), range, na.rm = TRUE)
    tibble(!!focal_cont := seq(max(map_dbl(ranges, 1)), min(map_dbl(ranges, 2)), length.out = settings$pred_n))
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
  # Grid repeated at every observed level of the marginalized covariate (level after level), averaged back to the grid after prediction
  grid_df <- pred_df
  if (!is.null(marg)) {
    marg_levels <- intersect(levels(factor(covs[[marg]])), unique(as.character(covs[[marg]])))
    marg_w <- as.numeric(table(factor(as.character(covs[[marg]]), levels = marg_levels))) / length(covs[[marg]])
    pred_df <- map(marg_levels, \(k) mutate(grid_df, !!marg := factor(k, levels = levels(factor(covs[[marg]]))))) %>% list_rbind()
  }
  # Non-focal hinge distance terms at each habitat's reference (metres, scaled by the distance SD): open habitats at the shared distance outside forest, forest at its reference depth; each term is 0 on the other side of the edge; a model with only one of the two terms (e.g. no depth inside forest) sets just that one
  if (!is.null(settings$hinge_ref_m) && any(c("Dist_open", "Dist_inside") %in% names(held))) {
    hab_var <- intersect(c(focal_cat, "Habitat_split_rip", "Habitat_split", "Habitat"), names(pred_df))[1]
    # Riparian forest (habitat split with riparian forest as its own level) lies inside forest too
    in_forest <- as.character(pred_df[[hab_var]]) %in% c("Bosque", "Riparian")
    dist_sd <- filter(scaling, Process == "occupancy", Covariate == "Dist_forest")$SD
    if ("Dist_open" %in% names(held)) pred_df$Dist_open <- if_else(in_forest, 0, settings$hinge_ref_m[["Dist_open"]] / dist_sd)
    if ("Dist_inside" %in% names(held)) pred_df$Dist_inside <- if_else(in_forest, settings$hinge_ref_m[["Dist_inside"]] / dist_sd, 0)
  }

  ## Design matrix with exactly the model's columns
  # Stops if a level in the data has no column in the model (e.g. a Mosaic level left in a list whose model was fit without it), which would otherwise be predicted silently as the reference level
  # Each factor's reference is the level without a model column (e.g. forest in a forest-reference fit), set through treatment contrasts so the level order (and the legend) stays as in the data
  ref_contrasts <- map(set_names(keep(model_vars, \(v) is.factor(covs[[v]]))), \(v) {
    lv <- levels(covs[[v]])
    base <- which(!paste0(v, lv) %in% model_cols)
    if (length(base) == 1) contr.treatment(lv, base = base) else NULL
  }) %>% compact()
  X0 <- model.matrix(form, data = pred_df, contrasts.arg = if (length(ref_contrasts) > 0) ref_contrasts)
  # model.matrix() silently drops rows with a missing value (e.g. a reference value left NA)
  if (nrow(X0) != nrow(pred_df)) stop(nrow(pred_df) - nrow(X0), " prediction rows have missing covariate values")
  missing_cols <- setdiff(model_cols, colnames(X0))
  extra_cols <- setdiff(colnames(X0), model_cols)
  if (length(missing_cols) > 0) stop("Prediction matrix lacks model columns: ", paste(missing_cols, collapse = ", "))
  if (length(extra_cols) > 0) stop("Prediction matrix has columns the model lacks (data and model do not match): ", paste(extra_cols, collapse = ", "))
  X0 <- X0[, model_cols, drop = FALSE]

  ## Predicted probabilities with random and spatial effects at 0, for every posterior draw and species (draws x species x predictions, the layout predict() returns); species coefficients are named "<coefficient>-<species>" in multi-species fits
  coefs <- Occ_mod[[c(occupancy = "beta.samples", detection = "alpha.samples")[[response]]]]
  pred_samples <- vapply(sp_names, \(sp) {
    plogis(as.matrix(coefs[, if (is.null(Occ_mod$sp.names)) colnames(X0) else paste(colnames(X0), sp, sep = "-"), drop = FALSE]) %*% t(X0))
  }, matrix(0, nrow(coefs), nrow(X0))) %>%
    aperm(c(1, 3, 2))
  # Weighted average over the marginalized covariate's levels, within each draw and species
  if (!is.null(marg)) {
    pred_samples <- reduce(seq_along(marg_levels), \(acc, l) acc + marg_w[l] * pred_samples[, , (l - 1) * nrow(grid_df) + seq_len(nrow(grid_df)), drop = FALSE], .init = 0)
    pred_df <- grid_df
  }

  ## Per-species posterior means, and the community curve (mean across species within each draw, then quantiles)
  probs <- c((1 - settings$ci_level) / 2, 0.5, 1 - (1 - settings$ci_level) / 2)
  spp_mean <- t(apply(pred_samples, c(2, 3), mean))
  colnames(spp_mean) <- sp_names
  species_df <- as_tibble(spp_mean) %>%
    mutate(.pred = row_number()) %>%
    pivot_longer(-.pred, names_to = "species", values_to = "mean") %>%
    left_join(mutate(pred_df, .pred = row_number()), by = ".pred")
  comm_draws <- apply(pred_samples, c(1, 3), mean)
  comm_quants <- apply(comm_draws, 2, quantile, probs = probs)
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
  # Breaks at multiples of 2, so 0 is labeled whenever it is in range (e.g. years from the farm's mean survey date)
  if (x_var %in% settings$integer_axes) marginal_plot <- marginal_plot + scale_x_continuous(breaks = \(lims) seq(2 * ceiling(lims[1] / 2), floor(lims[2]), by = 2))

  y_lab <- if (is.null(Occ_mod$sp.names)) c(occupancy = "Occupancy probability", detection = "Detection probability")[[response]] else c(occupancy = "Mean occupancy across species", detection = "Mean detection across species")[[response]]
  has_re <- isTRUE(Occ_mod[[c(occupancy = "muRE", detection = "pRE")[[response]]]])
  re_label <- c(occupancy = "with no spatial effect", detection = "")[[response]]
  if (has_re) re_label <- paste(c(occupancy = "at an average farm unit", detection = "for an average collector team")[[response]], re_label)
  caption <- sprintf("%s. Bold: mean across %d species, %g%% CrI, %s; other covariates at their mean or reference level%s.%s", model_tag, length(sp_names), 100 * settings$ci_level, str_trim(re_label), if (is.null(marg)) "" else paste0(", averaged over ", marg, " weighted by its levels' shares of location-periods"), if (show_species) " Faint: posterior mean of each species." else "")
  marginal_plot <- marginal_plot +
    labs(x = if (is.null(focal_cont)) NULL else settings$axis_labels[x_var] %|% x_var, y = y_lab, color = NULL, fill = NULL, caption = if (settings$show_caption) str_wrap(caption, 110) else NULL) +
    theme(plot.caption = element_text(hjust = 0))

  # Optional larger axis and legend text (points), for panels a report shrinks to sit side by side
  if (!is.null(settings$text_size)) marginal_plot <- marginal_plot + theme(axis.text = element_text(size = settings$text_size), axis.title = element_text(size = settings$text_size + 2), legend.text = element_text(size = settings$text_size), legend.title = element_text(size = settings$text_size + 2))
  out_file <- paste0(out_dir, "/marginal_", paste(c(model_tag, tolower(c(focal_cat, focal_cont))), collapse = "_"), if (settings$facet_by_cat) "_facet" else "", ".png")
  ggsave(out_file, marginal_plot, width = 8, height = 5.5, bg = "white")
  print(marginal_plot)
  # The community curve's draws (draws x predictions, columns in the order of the plot data's rows) ride on the returned plot for callers that show the full posterior
  attr(marginal_plot, "comm_draws") <- comm_draws
  # The returned plot keeps this function's environment, so drop the fit and prediction array, or every kept plot holds its ~2 GB fit
  rm(Occ_mod, coefs, pred_samples, X)
  invisible(marginal_plot)
}

## Post-hoc trait models
# Display labels for the trait-model contrasts (each silvopasture type vs pasture and vs forest), the trait terms, and the order of the trait models, shared by the post-hoc trait script and the progress report
posthoc_contrast_labels <- c(Lf_vs_pasture = "(a) Live fences vs. pasture", Dt_vs_pasture = "(b) Dispersed trees vs. pasture", Lf_vs_forest = "(c) Live fences vs. forest", Dt_vs_forest = "(d) Dispersed trees vs. forest")
# The same for fits with silvopasture as one habitat
posthoc_contrast_labels_ssp <- c(Ssp_vs_pasture = "(a) Silvopasture vs. pasture", Ssp_vs_forest = "(b) Silvopasture vs. forest")
posthoc_term_labels <- c(
  Body_size = "Body size (PC1 of mass, tail, tarsus)", HWI = "Hand-wing index", Beak_size = "Beak size (PC1)", Beak_shape = "Beak shape (PC2)",
  Eye_resid = "Eye size relative to body size",
  Habitat.DensityOpen = "Open habitat (vs. dense)", Habitat.DensitySemi_open = "Semi-open habitat (vs. dense)", Migration_avoLong_distance = "Long-distance migrant (vs. resident)", Migration_avoPartial = "Partial migrant (vs. resident)",
  Trophic.LevelHerbivore = "Herbivore (vs. carnivore)", Trophic.LevelOmnivore = "Omnivore (vs. carnivore)", Gen_length = "Generation length",
  Elev_range = "Elevational range", Range.Size = "Geographic range size", Forest_specialization = "Forest specialization", Habitat_breadth = "Habitat breadth", Diet_breadth = "Diet breadth",
  Clutch_mean = "Clutch size", Nest_ground_bushTRUE = "Nests on the ground or in bushes", N_nest_locs_sheard = "Number of nest sites used", Nest_exposure = "Nest enclosure (open to enclosed)",
  Nest_locs_multiTRUE = "Two or more nest site types (vs. one)", Sensitivity_mhTRUE = "Medium or high sensitivity to disturbance (vs. low)", Foraging_stratum = "Foraging stratum (ground to canopy)"
)
# Trait models in the coefficient plot from top to bottom: life history sits between specialization and clutch size, as clutch size marks both life-history speed and nesting, and eye size (light sensitivity) bridges morphology and specialization
posthoc_model_order <- c("Morphology", "Eye_size", "Specialization", "Life_history", "Clutch_size", "Nest_location", "Nest_exposure")
# Fit one postHocLM trait model on a subset of species: y_draws = draws-by-species table of one contrast (columns Genus_species), trait_data = a postHocLM data list for the full species set (covs with a Species_ayerbe column, y whose columns name the same species in the same order), keep_species = species to keep (Genus_species); a categorical trait left with one level in the subset is dropped from that subset's model; returns the fit and the subset's trait table
# Priors of every postHocLM trait model (user, 2026-12-16): the occupancy model's community-mean prior, Normal(0, variance 2.72), on the intercept and every trait coefficient, and the project's inverse-gamma(1, 0.1) on the residual variance (postHocLM's defaults, Normal(0, 100) and inverse-gamma(0.001, 0.001), implied species' contrasts far wider than observed)
posthoc_priors <- list(beta.normal = list(mean = 0, var = 2.72), tau.sq.ig = c(1, 0.1))
posthoc_subset_fit <- function(y_draws, trait_data, formula, keep_species, priors = posthoc_priors) {
  rows <- stringr::str_replace(as.character(trait_data$covs$Species_ayerbe), " ", "_") %in% keep_species
  covs <- droplevels(trait_data$covs[rows, ])
  traits <- dplyr::select(covs, -Species_ayerbe)
  single <- names(traits)[purrr::map_lgl(traits, \(x) !is.numeric(x) && dplyr::n_distinct(x) < 2)]
  form <- if (length(single)) update(formula, as.formula(paste("~ . -", paste(single, collapse = " - ")))) else formula
  list(fit = spOccupancy::postHocLM(formula = form, data = list(y = y_draws[, colnames(trait_data$y)[rows]], covs = covs), priors = priors), covs = covs)
}

# Coefficient plot of the trait models: posterior mean, 95% CrI (thin bar) and 90% CrI (thick bar) of every non-intercept coefficient, one column per contrast and one row block per trait model, colored dark where the 95% CrI excludes zero and light where only the 90% CrI does; posthoc_summary is the post-hoc trait script's summary table (Contrast, Model, Term, Mean, Lower, Upper, Lower90, Upper90)
plot_posthoc_traits <- function(posthoc_summary, contrast_labels = posthoc_contrast_labels, term_labels = posthoc_term_labels, model_order = posthoc_model_order) {
  posthoc_summary |>
    dplyr::filter(Term != "(Intercept)") |>
    dplyr::mutate(Contrast = factor(contrast_labels[Contrast], levels = contrast_labels),
                  Model = factor(Model, levels = model_order),
                  Trait = forcats::fct_rev(forcats::fct_inorder(term_labels[Term])),
                  Direction = dplyr::case_when(Lower > 0 ~ "Positive 95", Upper < 0 ~ "Negative 95", Lower90 > 0 ~ "Positive 90", Upper90 < 0 ~ "Negative 90", .default = "Overlaps zero")) |>
    ggplot2::ggplot(ggplot2::aes(x = Mean, y = Trait, colour = Direction)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_linerange(ggplot2::aes(xmin = Lower, xmax = Upper), linewidth = 0.3) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = Lower90, xmax = Upper90), linewidth = 1.1) +
    ggplot2::geom_point(size = 1.6) +
    # One row block per trait model, separated by space instead of labelled strips; the caption names the models
    ggplot2::facet_grid(Model ~ Contrast, scales = "free_y", space = "free_y") +
    ggplot2::scale_colour_manual(values = c(`Positive 95` = "#1f5fae", `Positive 90` = "#8db8ea", `Negative 95` = "#b23a0a", `Negative 90` = "#f0a274", `Overlaps zero` = "grey55"), guide = "none") +
    ggplot2::labs(x = "Change in the species' silvopasture effect (log-odds)", y = NULL) +
    ggplot2::theme_minimal(base_size = 8) +
    ggplot2::theme(strip.text.y = ggplot2::element_blank(), strip.text.x = ggplot2::element_text(face = "bold", hjust = 0, size = 8), panel.spacing.y = ggplot2::unit(6, "pt"), panel.spacing.x = ggplot2::unit(8, "pt"), panel.border = ggplot2::element_rect(fill = NA, colour = "grey85"))
}
