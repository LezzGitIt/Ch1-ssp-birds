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
# Condense a fitted multi-species model (object or .rds path) into a small list holding everything the model log (spOcc_model_notes.xlsx) records, plus the community-level draws, so a fit made on another machine can be logged and its community effects explored without moving the multi-GB fit; saved as an .rds when save_path is given (default for a path input: the fit's name with a _summary suffix)
# gof_draws: number of posterior draws the goodness-of-fit check uses, drawn at random (gof_seed) from all chains; NULL uses every draw
summarize_fit <- function(fit, save_path = NULL, gof = FALSE, gof_draws = 200, gof_seed = 1){
  if (is.character(fit)) {
    if (is.null(save_path)) save_path <- sub("\\.rds$", "_summary.rds", fit)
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
    saveRDS(out, save_path)
    cat("Saved fit summary", save_path, "\n")
  }
  out
}

## Fit lookup
# Path of the one saved fit named Occ_mod_<n_species>spp_<fit_tag>_<date>.rds in fit_dir, so a script can name a fit by species set and model without knowing the date it was fitted on (e.g. a fit made on another machine); stops if there is none or more than one, rather than picking the newest
find_fit <- function(n_species, fit_tag, fit_dir = "Derived/Rdata/Model_output/Temporal") {
  fits <- list.files(fit_dir, pattern = paste0("^Occ_mod_", n_species, "spp_", fit_tag, "_\\d{4}-\\d{2}-\\d{2}\\.rds$"), full.names = TRUE)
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
    spOccupancy::tMsPGOcc(occ.formula = occ.formula, det.formula = settings$det.formula, data = data[c("y", "occ.covs", "det.covs")], inits = c(list(z = z.inits), inits), n.batch = len$n.batch, batch.length = settings$batch.length, accept.rate = 0.43, ar1 = settings$ar1, n.omp.threads = 1, verbose = TRUE, n.report = 100, n.burn = len$n.burn, n.thin = len$n.thin, n.chains = len$n.chains)
  }
  cat("Finished", tag, format(Sys.time()), "| wall", format(Sys.time() - start), "\n")
  if (!smoke) {
    saveRDS(mod, save_path); cat("SAVED", save_path, "\n")
    # Small summary beside the fit for the model log, so a fit from another machine can be logged without copying it; an error here must not stop the sections still to run
    tryCatch(summarize_fit(mod, sub("\\.rds$", "_summary.rds", save_path)), error = function(e) message("Fit summary failed: ", conditionMessage(e)))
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
