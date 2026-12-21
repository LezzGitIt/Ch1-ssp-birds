## PhD birds in silvopastoral landscapes ##
# Directed acyclic graphs (DAG)
# This script specifies the causal assumptions, i.e. the mechanistic relationships between variables, for PhD dissertation. 

# Background --------------------------------------------------------------
# Goal: Estimate the direct effect of silvopasture on biodiversity

# When specifying the DAG, we focus on the mechanistic relationships between variables. Variables that are just statistically correlated (but no mechanistic link) do not end up in the DAG. Thus, causal modeling helps us determine the appropriate variables to include (or not include) to obtain unbiased estimates of the parameters of interest. But they are non-parametric: they do not make assumptions regarding the functional form or the distribution of the response variable

# Rationale ---------------------------------------------------------------

# Components of the detectability model that also influence the ecological process of interest can be included 
# Canopy height more relevant in the forest-only dataset. In the land-use gradient dataset / models, I already have binary forest (represented by lc_50m in DAG) in the detectability model 
# Time influences local landcover (quality) directly through tree characteristics, and indirectly through sampling
# Time influences biodiversity through forest growth extinction debts

# Libraries ---------------------------------------------------------------

library(tidyverse)
library(dagitty)
library(ggdag)
# ggdag masks dplyr's filter(); the local tests filter ordinary data frames
filter <- dplyr::filter
# The local tests' Pillai-trace test for categorical nodes needs the CCP package installed (not attached)

# Simple DAG --------------------------------------------------------------
# Specify relationships for simplified dag
dag_simple <- dagify(
  Biodiversity ~ Local_LC + ssp_300m + Climate + Unknown, #Time_since_planting + Landscape_forest + Elevation 
  ssp_300m ~ Climate + Unknown,
  Unknown ~ Spatial_auto,
  exposure = c("Local_LC", "ssp_300m"), 
  outcome = "Biodiversity",
  latent = c("Unknown") 
)
# Adjustment set - Remove latent variables to see
adjustmentSets(dag_simple, type = "minimal") 

# Plot
tidy_dagitty(dag_simple, layout = "fr") %>% 
  ggdag_status(text_col = "black",
               text = TRUE, 
               edge_type = "link_arc",
               node_size = 20,
               text_size = 3, 
               stylized = TRUE) + 
  theme_dag() + 
  guides(fill = "none", color = "none")

# More complex DAG --------------------------------------------------------
## Specify relationships
dag_complex <- dagify(
  Biodiversity_obs ~ Biodiversity + Obs_skill + lc_50m, #+ Canopy_height
  Obs_skill ~ Sampling,
  Sampling ~ Time, 
  Biodiversity ~ lc_50m + Habitat_structure + ssp_300m + forest_300m + Climate + Landscape_forest + Dist_forest + Time + Unknown, #Time_since_planting  + Elevation
  lc_50m ~ Time + Sampling + Farmer_values,
  # Sampling protocols chose where points were surveyed, and a point's location fixes its climate, so the habitats sit at different places along the rainfall gradient (2026-11-25: pasture points wetter than live-fence points): a backdoor path from local land cover through sampling and climate, closed by conditioning on climate
  Climate ~ Sampling,
  # Local land cover is the habitat type; its structure (canopy density, tree height) grows with rainfall and time since planting, so climate shapes the habitat within a type rather than which type a point is; structure is a mediator, not adjusted for, and the type-specific climate response is the habitat-by-rainfall interaction
  Habitat_structure ~ lc_50m + Climate + Time,
  # The 50 m point-count disc lies inside the 300 m buffer, so the point's own land cover enters the buffer's shares (median forest within 300 m: 38% at forest points vs 11-16% at open points; silvopasture within 300 m: 22% at silvopasture points, 19% at pasture, 7% at forest); added 2026-11-25 after the local tests found both shares strongly dependent on sampling given climate, which these arrows explain (forest-heavy programs sampled forest points)
  # With these arrows the 300 m shares are partly mediators of the point's habitat, so conditioning on them targets the controlled direct effect of habitat (same landscape, different local habitat), identified given climate, landscape forest, time and the spatial unknowns (Unknown, the spatial random effect's stand-in), which also confound the shares and biodiversity
  ssp_300m ~ lc_50m + Climate + Farmer_values + Buffer_300m + Unknown,
  forest_300m ~ lc_50m + Farmer_values + Climate + Buffer_300m,
  Landscape_forest ~ Farmer_values + Sampling + Climate,
  # Distance to the forest edge depends on the habitat (a forest point is inside forest) and on where surveyors placed points relative to edges (silvopasture points sit closer to forest than pasture points): a mediator for the forest contrast, a confounder for silvopasture vs pasture, so adjusting for it is needed and habitat effects are read at a fixed distance
  # No pasture point lies closer than ~33 m to forest (a point at the edge is labelled forest), so forest vs pasture at the same distance is never observed; compare forest at its typical depth with the open habitats at a shared distance instead
  # More forest near a point puts the forest edge closer (local tests: partial correlation -0.58 between distance and forest within 300 m given sampling and habitat before this arrow was added, 2026-11-25)
  Dist_forest ~ lc_50m + Sampling + forest_300m,
  Unknown ~ Spatial_auto,
  exposure = c("lc_50m"), #, "ssp_300m"
  outcome = "Biodiversity", 
  latent = c("Buffer_300m", "Habitat_structure") #"Unknown", "Farmer_values"
)
# Adjustment set - Remove latent variables to see
adjustmentSets(dag_complex, type = "minimal") # all
# Silvopasture and forest within 300 m share one fixed buffer area, so one share cannot rise without another falling (digitization choices, e.g. drawing a stand as forest or as dispersed trees, add to this): a backdoor path through forest within 300 m, closed by conditioning on it; the buffer is marked latent because it cannot be adjusted for separately from its shares
adjustmentSets(dag_complex, exposure = "ssp_300m", type = "minimal")

# Plot
set.seed(123)
dag_complex_plot <- tidy_dagitty(dag_complex, layout = "fr") %>%
  ggdag_status(text_col = "black",
               text = TRUE,
               edge_type = "link_arc",
               node_size = 20,
               text_size = 3,
               stylized = TRUE) +
  theme_dag() +
  guides(fill = "none", color = "none")
dir.create("Figures/DAGs", showWarnings = FALSE)
ggsave("Figures/DAGs/dag_complex.png", dag_complex_plot, width = 8, height = 6, bg = "white")
print(dag_complex_plot)

# >Test implied conditional independencies --------------------------------
### The DAG claims that some pairs of measured variables are independent given others; local tests check those claims against the surveyed points (Ankan, Wessels & Textor 2021, Current Protocols), and a clear dependence means a missing arrow or common cause
# Judged by effect size as well as the p-value: rows repeat locations across year-groups and points cluster on farms, so p-values are too small and confidence intervals too narrow
# Unit: one row per location and year-group (the land-cover shares and distances are updated per year-group; seasons within a year-group share them, except landscape canopy cover, averaged over seasons)
# Covariates from the all-species stacked list on the corrected land cover (the covariates do not depend on the species set); the landscape canopy table covers only its location-periods
stacked_list_path <- "Derived/Rdata/Model_input/Stacked/msOcc_l_meta_271_dat0212.rds"
lsm_path <- "../Farm_diversity/Derived/Excels/Event_covs_lsm.csv"
ring_covs_path <- "Derived/Excels/Model_inputs/Scale_of_effect_fit_covs.csv"
landscape_radius_m <- 1500
# Terrain slope and topographic position per location (written by the terrain script), for the time DAG's terrain nodes
terrain_path <- "Derived/Excels/Model_inputs/Terrain_slope_by_location.csv"
# Partial correlation (or its categorical analogue) marking a negligible and a substantial dependence
ci_effect_small <- 0.1
ci_effect_large <- 0.3

## Measured nodes
# Sampling is coded as program-by-year-group, so it also fixes Time (the year-group), which is merged into it for testing; climate is annual rainfall, forest_300m and ssp_300m the forest and silvopasture shares within 300 m, Landscape_forest canopy cover within 1.5 km, Dist_forest the signed distance to the forest edge
occ_covs <- as_tibble(readRDS(stacked_list_path)$occ.covs) %>% mutate(across(c(Id_survey, Year_grp, Season), as.character))
forest_300 <- read_csv(lsm_path, show_col_types = FALSE) %>% distinct(Id_survey = as.character(Id_survey), Year_grp = as.character(Year_grp), forest)
landscape_cover <- read_csv(ring_covs_path, col_types = cols(Id_survey = "c", Year_grp = "c", Season = "c")) %>% filter(Radius_m == landscape_radius_m) %>% select(Id_survey, Year_grp, Season, Cover_pct)
dag_data <- occ_covs %>%
  left_join(forest_300, by = c("Id_survey", "Year_grp"), relationship = "many-to-one") %>%
  left_join(landscape_cover, by = c("Id_survey", "Year_grp", "Season"), relationship = "one-to-one") %>%
  group_by(Id_survey_no_dc, Year_grp) %>%
  summarise(Sampling = factor(paste(first(Uniq_db), first(Year_grp))), lc_50m = first(Habitat), Climate = first(Tot_prec), Dist_forest = first(Dist_forest), ssp_300m = first(ssp), forest_300m = first(forest), Landscape_forest = mean(Cover_pct), .groups = "drop") %>%
  select(-Id_survey_no_dc, -Year_grp) %>%
  as.data.frame()
stopifnot(!anyNA(dag_data))

## Testing DAG: Time merged into Sampling, every unmeasured node latent, so only claims among measured variables are listed
test_edges <- dagitty::edges(dag_complex) %>%
  mutate(across(c(v, w), \(x) if_else(x == "Time", "Sampling", x))) %>%
  filter(v != w) %>%
  distinct(v, w)
dag_test <- dagitty(paste0("dag{", paste(test_edges$v, "->", test_edges$w, collapse = "; "), "}"))
latents(dag_test) <- setdiff(names(dag_test), names(dag_data))
# Pillai-trace tests handle the categorical habitat and sampling nodes: for two continuous variables the estimate is their partial correlation with its 95% CI, and for a categorical node the root-mean-square canonical correlation (same 0-1 scale as an absolute correlation), for which dagitty gives no CI (it returns the estimate in both bounds, set to NA here)
ci_tests <- localTests(dag_test, dag_data, type = "cis.pillai", abbreviate.names = FALSE) %>%
  rownames_to_column("Claim") %>%
  rename(Lower = `2.5%`, Upper = `97.5%`, P_value = p.value, Estimate = estimate) %>%
  mutate(across(c(Lower, Upper), \(x) if_else(Lower == Upper, NA, x)),
         Dependence = case_when(abs(Estimate) >= ci_effect_large ~ "Substantial", abs(Estimate) >= ci_effect_small ~ "Weak", .default = "Negligible"),
         across(c(Estimate, Lower, Upper), \(x) round(x, 3)), P_value = signif(P_value, 3)) %>%
  arrange(desc(abs(Estimate)))
write_csv(ci_tests, "Derived/Excels/Other/DAG_local_tests.csv")
print(ci_tests)

## Plot: one row per claim, the dependence with its 95% CI against the negligible and substantial bands
ci_tests_plot <- ggplot(ci_tests, aes(x = Estimate, y = fct_reorder(Claim, abs(Estimate)), colour = Dependence)) +
  annotate("rect", xmin = -ci_effect_small, xmax = ci_effect_small, ymin = -Inf, ymax = Inf, alpha = 0.15) +
  geom_vline(xintercept = c(-ci_effect_large, ci_effect_large), linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = 0) +
  geom_pointrange(aes(xmin = Lower, xmax = Upper)) +
  scale_colour_manual(values = c(Negligible = "grey40", Weak = "#E69F00", Substantial = "#D55E00")) +
  labs(x = "Conditional dependence (partial correlation or Pillai analogue)", y = NULL)
ggsave("Figures/DAGs/dag_complex_local_tests.png", ci_tests_plot, width = 9, height = 0.3 * nrow(ci_tests) + 1.5, bg = "white")
print(ci_tests_plot)

# >Rivers -----------------------------------------------------------------
### The complex DAG plus rivers, for the silvopasture estimand (ssp_300m -> Biodiversity); the forest-only models of the Fd-pd repo condition on lc_50m by fitting to forest points only (user, 2026-12-04)
# River: a river or stream at the point. Riparian: the site table's riparian forest label (the models' Riparian covariate), which measures River imperfectly and exists only at forest points; programs also differed in where they placed forest points and how they applied the label (Unillanos labeled 9 of its 10 forest locations riparian; Gaica distancia recorded no forest type, so its 5 riparian forest locations of 31 come from a later Google Earth review). Stream_buffer: streams elsewhere in the 300 m buffer, not at the point
# A river at the point keeps the point forested (gallery forest), and rivers shape forest and silvopasture cover in the buffer (riparian forest points: mean canopy-weighted silvopasture in the 50-300 m ring 6.3% vs 5.0% at other forest points; +2.7 percentage points within the 7 farms that have both types)
river_arrows <- "River -> lc_50m; River -> forest_300m; River -> ssp_300m; River -> Habitat_structure; River -> Biodiversity; River -> Riparian; lc_50m -> Riparian; Sampling -> Riparian; Stream_buffer -> forest_300m; Stream_buffer -> ssp_300m"
complex_arrows <- dagitty::edges(dag_complex) %>% mutate(arrow = paste(v, "->", w)) %>% pull(arrow)
# Habitat_structure is observed here: the forest-only model measures it by canopy height at the point
river_dag <- function(extra_arrows = NULL, latent = c("Buffer_300m", "Stream_buffer")) {
  dag <- dagitty(paste0("dag{", paste(c(complex_arrows, river_arrows, extra_arrows), collapse = "; "), "}"))
  exposures(dag) <- "ssp_300m"
  outcomes(dag) <- "Biodiversity"
  latents(dag) <- latent
  dag
}
# Covariates of the forest-only model of all species at forest points (forest-point section of the multi-season fitting script, as fitted 2026-12-15): Dist_forest stands for its edge indicator and depth beyond the edge zone, Landscape_forest for canopy cover and woody canopy height within 1.5 km (and their interaction), Habitat_structure for canopy height at the point, Climate for annual precipitation, Time for survey date and Unknown for the spatial random effect
forest_model_set <- c("lc_50m", "Dist_forest", "forest_300m", "Landscape_forest", "Habitat_structure", "Climate", "Time", "Riparian", "Unknown")
dag_river_scenarios <- list(
  "Riparian measures River without error, buffer streams act only through land cover" = river_dag(),
  "Riparian measures River without error, buffer streams also affect occupancy" = river_dag("Stream_buffer -> Biodiversity"),
  "Riparian an imperfect measure of River (River latent)" = river_dag(latent = c("Buffer_300m", "Stream_buffer", "River"))
)
# With River observed, its adjustment stands for adjusting for the Riparian label; canopy height at the point is not a descendant of silvopasture, so the model set is checked with and without it
river_checks <- imap(dag_river_scenarios, \(dag, scenario) {
  model_set <- if ("River" %in% latents(dag)) forest_model_set else c(forest_model_set, "River")
  tibble(Scenario = scenario, Identified = length(adjustmentSets(dag, type = "minimal")) > 0, Forest_model_valid = isAdjustmentSet(dag, model_set), Valid_without_canopy_height = isAdjustmentSet(dag, setdiff(model_set, "Habitat_structure")))
}) %>% list_rbind()
write_csv(river_checks, "Derived/Excels/Other/DAG_river_checks.csv")
print(river_checks)
adjustmentSets(dag_river_scenarios[[1]], type = "minimal")

## Plot a simplified version: the river nodes, the exposure, the outcome and the land-cover nodes they connect to, with the arrows among them taken from the full DAG (the other confounders are omitted from the plot only)
focus_coords <- tribble(
  ~name, ~x, ~y,
  "ssp_300m", 0, 1,
  "Biodiversity", 5, 1,
  "River", 1.5, 3,
  "Riparian", 3, 4.2,
  "Sampling", 5, 4.2,
  "lc_50m", 4, 2.6,
  "forest_300m", 2.5, -0.5,
  "Buffer_300m", 0, -1.5,
  "Stream_buffer", 3.5, -1.8
)
focus_arrows <- dagitty::edges(dag_river_scenarios[[1]]) %>% filter(v %in% focus_coords$name, w %in% focus_coords$name) %>% mutate(arrow = paste(v, "->", w)) %>% pull(arrow)
dag_river_simple <- dagitty(paste0("dag{", paste(focus_arrows, collapse = "; "), "}"))
exposures(dag_river_simple) <- "ssp_300m"
outcomes(dag_river_simple) <- "Biodiversity"
# River drawn as unobserved: the Riparian label is its imperfect measurement
latents(dag_river_simple) <- intersect(latents(dag_river_scenarios[[3]]), focus_coords$name)
coordinates(dag_river_simple) <- list(x = deframe(select(focus_coords, name, x)), y = deframe(select(focus_coords, name, y)))
dag_river_plot <- tidy_dagitty(dag_river_simple) %>%
  ggdag_status(text_col = "black", text = TRUE, edge_type = "link", node_size = 22, text_size = 3, stylized = TRUE) +
  theme_dag() +
  guides(fill = "none", color = "none")
ggsave("Figures/DAGs/dag_river_simple.png", dag_river_plot, width = 8, height = 6, bg = "white")
print(dag_river_plot)

# >Simplified DAG for the report ----
### The river DAG reduced to the covariates the two occupancy models adjust for, to show each model's minimal adjustment set. One graph serves both models; they differ in the estimand: the all-sites model estimates the effect of local habitat with silvopasture and forest within 300 m and distance to the forest edge held fixed (a controlled direct effect, checked as a joint intervention on habitat and those three), the forest-only model the effect of silvopasture within 300 m at forest points (habitat fixed by fitting to forest points only)
# Simplifications: Sampling (where each program placed its points, recorded but not a model covariate) and Farmer_values (farmers' land-use decisions, unmeasured) keep their full-diagram arrows; Habitat_structure's paths fold into the arrows from habitat and River to occupancy; the observation nodes, Buffer_300m and Stream_buffer are left out. The check below confirms that the simple graph gives the same verdicts as the full one
simple_arrows <- c("Time -> lc_50m", "Time -> Biodiversity", "Time -> Sampling",
                   "Sampling -> lc_50m", "Sampling -> Climate", "Sampling -> Landscape_forest", "Sampling -> Dist_forest",
                   "Farmer_values -> lc_50m", "Farmer_values -> ssp_300m", "Farmer_values -> forest_300m", "Farmer_values -> Landscape_forest",
                   "Climate -> ssp_300m", "Climate -> forest_300m", "Climate -> Landscape_forest", "Climate -> Biodiversity",
                   "lc_50m -> ssp_300m", "lc_50m -> forest_300m", "lc_50m -> Dist_forest", "lc_50m -> Biodiversity",
                   "forest_300m -> Dist_forest", "forest_300m -> Biodiversity", "ssp_300m -> Biodiversity", "Landscape_forest -> Biodiversity", "Dist_forest -> Biodiversity",
                   "Unknown -> ssp_300m", "Unknown -> Biodiversity",
                   "River -> lc_50m", "River -> forest_300m", "River -> ssp_300m", "River -> Biodiversity")
dag_report <- dagitty(paste0("dag{", paste(simple_arrows, collapse = "; "), "}"))
latents(dag_report) <- "Farmer_values"
outcomes(dag_report) <- "Biodiversity"
## Each model's exposure(s) and covariates (River = the riparian forest label in the forest-only model; the all-sites model has no river term)
held_fixed <- c("ssp_300m", "forest_300m", "Dist_forest")
model_specs <- list(
  All_sites = list(exposure = c("lc_50m", held_fixed), covariates = c("Climate", "Landscape_forest", "Time", "Unknown")),
  Forest_only = list(exposure = "ssp_300m", covariates = c("lc_50m", "Dist_forest", "forest_300m", "Landscape_forest", "Climate", "Time", "River", "Unknown"))
)
with_exposure <- function(dag, exposure) { exposures(dag) <- exposure; dag }
## Verdicts in the simple graph and in the full river DAG (River observed); for the all-sites model also in the complex DAG without rivers, against which it was built
dag_report_checks <- imap(model_specs, \(spec, model) {
  set_text <- \(dag) map_chr(adjustmentSets(with_exposure(dag, spec$exposure), type = "minimal"), \(s) paste(sort(s), collapse = ", ")) %>% paste(collapse = " | ")
  tibble(Model = model, Exposure = paste(spec$exposure, collapse = ", "), Model_covariates = paste(spec$covariates, collapse = ", "),
         Valid_simple = isAdjustmentSet(with_exposure(dag_report, spec$exposure), spec$covariates),
         Valid_full_river = isAdjustmentSet(with_exposure(dag_river_scenarios[[1]], spec$exposure), spec$covariates),
         Valid_full_no_river = if (model == "All_sites") isAdjustmentSet(with_exposure(dag_complex, spec$exposure), spec$covariates) else NA,
         Valid_with_river_added = isAdjustmentSet(with_exposure(dag_report, spec$exposure), union(spec$covariates, "River")),
         Minimal_sets_simple = set_text(dag_report), Minimal_sets_full_river = set_text(dag_river_scenarios[[1]]))
}) %>% list_rbind()
write_csv(dag_report_checks, "Derived/Excels/Other/DAG_report_adjustment_sets.csv")
print(dag_report_checks)
# The simple graph must reach the full graph's verdict for each model, or it misrepresents the adjustment sets
stopifnot(identical(dag_report_checks$Valid_simple, dag_report_checks$Valid_full_river))

## Plot: one panel per model, nodes colored by their role in that model
report_labels <- c(lc_50m = "Local habitat", ssp_300m = "Silvopasture\nwithin 300 m", forest_300m = "Forest\nwithin 300 m", Dist_forest = "Distance to\nforest edge", Landscape_forest = "Canopy within\n1.5 km", Climate = "Precipitation", Time = "Survey date", Unknown = "Spatial\neffect", River = "River", Sampling = "Sampling\nprogram", Farmer_values = "Farmer decisions\n(unmeasured)", Biodiversity = "Occupancy")
report_coords <- tribble(
  ~name, ~x, ~y,
  "lc_50m", 0, 2,
  "Biodiversity", 6, 2,
  "ssp_300m", 1.8, 3.2,
  "forest_300m", 1.8, 0.6,
  "Dist_forest", 3.4, 1.6,
  "Climate", 4.6, 5.2,
  "Landscape_forest", 5.6, 0.3,
  "Time", 0, 4.6,
  "Sampling", 1.6, 6,
  "Farmer_values", 3.4, 6.2,
  "Unknown", 5.8, 4.4,
  "River", 0.8, -0.5
)
# Both mediators held fixed and confounders adjusted for are covariates in the model; they differ in why: a mediator lies on a path from the exposure to occupancy, so holding it fixed defines which part of the effect is estimated (here, the effect not through the surrounding landscape or the distance to the edge), while a confounder causes both exposure and occupancy and must be adjusted for to avoid bias
role_colors <- c(Exposure = "#E69F00", Outcome = "#56B4E9", "Mediator, held fixed" = "#F0E442", "Confounder, adjusted for" = "#B9DFB0", "Not adjusted" = "white", Unmeasured = "grey80")
plot_model_dag <- function(dag, spec, held = character(0), title, coords = report_coords, labels = report_labels, xlim = c(-0.6, 6.6), ylim = c(-1, 6.4), extra_roles = character(0), colors = role_colors) {
  dag_tidy <- tidy_dagitty(dag)$data %>% select(-x, -y, -xend, -yend) %>%
    left_join(coords, by = "name") %>%
    left_join(rename(coords, to = name, xend = x, yend = y), by = "to")
  nodes <- coords %>%
    mutate(label = labels[name],
           role = case_when(name %in% names(extra_roles) ~ extra_roles[name], name %in% held ~ "Mediator, held fixed", name %in% spec$exposure ~ "Exposure", name == "Biodiversity" ~ "Outcome", name %in% spec$covariates ~ "Confounder, adjusted for",
                            name %in% latents(dag) ~ "Unmeasured", .default = "Not adjusted"),
           role = factor(role, levels = names(colors)))
  ggplot(filter(dag_tidy, !is.na(to)), aes(x = x, y = y, xend = xend, yend = yend)) +
    geom_dag_edges_link(edge_colour = "grey55", edge_width = 0.4, start_cap = ggraph::rectangle(22, 11, "mm"), end_cap = ggraph::rectangle(22, 11, "mm"), arrow = grid::arrow(length = grid::unit(5, "pt"), type = "closed")) +
    geom_label(data = nodes, aes(x = x, y = y, label = label, fill = role), inherit.aes = FALSE, size = 3, linewidth = 0.3, lineheight = 0.9) +
    scale_fill_manual(values = colors, drop = FALSE, name = NULL) +
    coord_cartesian(xlim = xlim, ylim = ylim) +
    labs(title = title) +
    theme_dag() +
    theme(legend.position = "bottom", plot.title = element_text(size = 11))
}
dag_report_plot <- patchwork::wrap_plots(
  plot_model_dag(dag_report, list(exposure = "lc_50m", covariates = model_specs$All_sites$covariates), held = held_fixed, title = "(a) All sites: effect of local habitat"),
  plot_model_dag(dag_report, model_specs$Forest_only, title = "(b) Forest points only: effect of silvopasture within 300 m"),
  ncol = 2, guides = "collect") &
  theme(legend.position = "bottom")
# Panel b lacks the held-fixed and not-adjusted roles, so its legend would not merge with panel a's: show panel a's only
dag_report_plot[[2]] <- dag_report_plot[[2]] + theme(legend.position = "none")
ggsave("Figures/DAGs/dag_report_simple.png", dag_report_plot, width = 12, height = 5.5, bg = "white")
print(dag_report_plot)


# >No ssp_300m ----------------------------------------------------------
# Unclear whether we really have the data to include silvopasture in the matrix, so this DAG just focuses on the local landcover within 50m  

# Specify relationships
dag_LC <- dagify(
  Biodiversity ~ lc_50m + Climate + Landscape_forest + Tree_characteristics + Unknown, #Time_since_planting  + Elevation 
  lc_50m ~ Time + Climate + Farmer_values + Unknown, 
  Tree_characteristics ~ Time + Climate,
  Climate ~ Time,
  Landscape_forest ~ Farmer_values,
  Unknown ~ Spatial_auto,
  exposure = c("lc_50m"), 
  outcome = "Biodiversity" #,
  #latent = c("Unknown", "Farmer_values", "Tree_characteristics") 
)
# Adjustment set - Remove latent variables to see
adjustmentSets(dag_LC, type = "minimal") 

# Plot
tidy_dagitty(dag_LC, layout = "fr") %>% 
  ggdag_status(text_col = "black",
               text = TRUE, 
               edge_type = "link_arc",
               node_size = 20,
               text_size = 3, 
               stylized = TRUE) + 
  theme_dag() + 
  guides(fill = "none", color = "none")


# Time DAG ----
### Causal assumptions for the effect of survey date on occupancy and for its interaction with local habitat (interaction node as in Nilsson et al. 2021: the habitat-by-date node has both exposures as parents), checked against the covariates of the time model and the additive habitat model (user, 2026-12-19)
# Unit: one location-period; the exposure is its survey date. Nothing causes calendar time, and each funding round had its own goals, so survey date causes the sampling program, which decides which points, farms and habitats were surveyed (habitat, rainfall, rivers, landscape canopy, distance to edge, terrain, unmeasured spatial causes; user, 2026-12-20, replacing Program -> Date, which is Markov-equivalent, so the local tests are unchanged). Recorded as program-by-year-group, it cannot be adjusted for without removing the time variation itself, so it is unmeasured for the adjustment checks; the program's consequences are mediators of date, so the time estimand is the controlled direct effect with the measured ones held fixed.
# Farm stands for the farm and its time-invariant attributes, including the farmer's management, which acts on birds only through the land cover it shapes (habitat, silvopasture and forest nearby, landscape canopy), not directly; the sampling program, not the farm, places points relative to rivers and along the rainfall gradient (user, 2026-12-19).
# Survey date acts on occupancy directly (regional population change), through tree growth within a habitat (unmeasured, part of the effect) and through period shocks such as weather years (unmeasured; the species-level period random intercept treats them as noise around the trend); it is not drawn as changing the land-cover covariates, whose within-location change is small (user, 2026-12-19).
# Interaction confounding (Nilsson et al. 2021): a cause of both habitat and survey date changes how often the two occur together; here the sampling program (pasture and silvopasture surveyed only in 2019, 2022 and 2025-26, forest in all six year groups), whose paths to occupancy must be closed by measured covariates.
# The Program node is labeled "Site selection" in the figures (user, 2026-12-21): it stands for where each sampling program placed its points, which is not recorded; the program itself (GAICA, UBC, UNILLANOS, ...) is recorded and is its proxy in the local tests, but it nearly coincides with survey year, so it cannot be adjusted for
# Node names follow the report DAG (lc_50m = local habitat, Climate = rainfall, Unknown = unmeasured spatial causes, stood in for by the spatial factors; River = a river or stream at the point, measured imperfectly by the riparian forest label).
time_arrows <- c(
  "Date -> Program", "Program -> Farm", "Program -> lc_50m", "Program -> Climate", "Program -> River", "Program -> Landscape_forest", "Program -> Dist_forest", "Program -> Unknown",
  "Farm -> lc_50m", "Farm -> ssp_300m", "Farm -> forest_300m", "Farm -> Landscape_forest", "Farm -> Unknown",
  # A farm's location fixes its rainfall (local tests: rainfall vs farm given program 0.98 without this arrow; user, 2026-12-19)
  "Farm -> Climate",
  "Date -> Habitat_structure", "Date -> Period_shock", "Date -> Biodiversity",
  "Period_shock -> Biodiversity", "Habitat_structure -> Biodiversity", "lc_50m -> Habitat_structure", "Climate -> Habitat_structure",
  "Climate -> ssp_300m", "Climate -> forest_300m", "Climate -> Landscape_forest", "Climate -> Biodiversity",
  "lc_50m -> ssp_300m", "lc_50m -> forest_300m", "lc_50m -> Dist_forest", "lc_50m -> Biodiversity",
  "forest_300m -> Dist_forest", "forest_300m -> Biodiversity", "ssp_300m -> Biodiversity", "Landscape_forest -> Biodiversity", "Dist_forest -> Biodiversity",
  "Unknown -> ssp_300m", "Unknown -> Biodiversity",
  # Unmeasured spatial causes also shape forest nearby and landscape canopy (user, 2026-12-19): local tests found landscape canopy (300 m-1.5 km ring) and silvopasture within 300 m unrelated overall (r = -0.01) and given rainfall and program, but -0.34 given farm as well, so the dependence is within farms (position on the farm), and elevation (a farm-level variable, r = 0.89 with rainfall) does not remove it
  "Unknown -> Landscape_forest", "Unknown -> forest_300m",
  "River -> lc_50m", "River -> forest_300m", "River -> ssp_300m", "River -> Biodiversity",
  "lc_50m -> HxDate", "Date -> HxDate", "HxDate -> Biodiversity",
  # Habitat by silvopasture within 300 m as a second interaction node, the habitat-by-silvopasture model's estimand (user, 2026-12-21)
  "lc_50m -> HxSsp", "ssp_300m -> HxSsp", "HxSsp -> Biodiversity",
  # Elevation (from the Farm_diversity DAG; user, 2026-12-20): the program and farm fix it; it sets rainfall (r = 0.89) and landscape canopy and acts on occupancy directly; given rainfall it was unrelated to habitat, the 300 m shares and distance in the local tests
  "Program -> Elevation", "Farm -> Elevation", "Elevation -> Climate", "Elevation -> Landscape_forest", "Elevation -> Biodiversity",
  # Slope (mean within 100 m, FABDEM): forest persists on slopes, which constrains where programs could place forest points (user kept Slope -> habitat although habitat was a sampling decision: without it the DAG claims an independence the data reject, 0.26), and shapes forest within 300 m and landscape canopy; no direct arrow to occupancy, since slope's microclimate role is carried by topographic position (user, 2026-12-20)
  "Program -> Slope", "Farm -> Slope", "Elevation -> Slope", "Slope -> lc_50m", "Slope -> forest_300m", "Slope -> Landscape_forest",
  # Topographic position at 500 m (valley vs ridge, the main microclimate gradient at 4 N; heat load and wetness index were nearly slope): a cause of local habitat, forest nearby, landscape canopy, distance to edge and rivers, and of occupancy through microclimate, so it is the models' one terrain term (user, 2026-12-20; 500 m because 1 km measures broad landform and adds test failures)
  "Program -> TopoPos", "Farm -> TopoPos", "Elevation -> TopoPos", "TopoPos -> lc_50m", "TopoPos -> forest_300m", "TopoPos -> Landscape_forest", "TopoPos -> Dist_forest", "TopoPos -> River", "TopoPos -> Biodiversity")
make_time_dag <- function(arrows) {
  dag <- dagitty(paste0("dag{", paste(arrows, collapse = "; "), "}"))
  latents(dag) <- intersect(c("Program", "Habitat_structure", "Period_shock"), names(dag))
  outcomes(dag) <- "Biodiversity"
  dag
}
## Scenarios: the main diagram, and an alternative in which farm management also affects birds directly (what a farm term would guard against)
time_dags <- list(Main = make_time_dag(time_arrows), Farm_to_occupancy = make_time_dag(c(time_arrows, "Farm -> Biodiversity")))

# >Adjustment-set checks ----
# Estimands: the time model's within-habitat date effect (exposure survey date and the habitat-by-date node, through which the date effect differs by habitat; habitat an adjusted modifier) and its habitat-by-date interaction (habitat a joint exposure with the land cover the habitat model holds fixed), and the additive model's habitat effect (silvopasture and forest within 300 m and distance to edge held fixed, as in the report DAG); covariates as in the planned fits (no between-farm date term, user 2026-12-19; River as the riparian forest indicator and topographic position, user 2026-12-20)
# With Date -> Program every covariate is downstream of date, so the time estimands are controlled direct effects: the covariates that descend from date join the exposure set (held fixed), and only the rest are checked as an adjustment set
# Covariates as in the terrain fits (every fit from 2026-12-20 on carries Tpi_500 + Elev_dev; user): TopoPos is Tpi_500, and Elevation counts as adjusted through Elev_dev (elevation minus the farm's mean) for its within-farm part, with rainfall (r = 0.89 with elevation) and the spatial factors assumed to carry its between-farm part, an assumption the methods state (the non-spatial twins' farm intercept closes it exactly)
# Columns: the terrain fits (Unknown stood in for by the spatial factors), the same without the two terrain terms (the earlier fits, e.g. Meta_gradient rows 102 and 103), and the non-spatial twins (a farm random intercept instead of the spatial factors)
terrain_nodes <- c("TopoPos", "Elevation")
time_specs <- list(
  Time_within_habitat = list(model = "Time model", exposure = c("Date", "HxDate"), covariates = c("lc_50m", held_fixed, "Climate", "Landscape_forest", "River", terrain_nodes, "Unknown")),
  Habitat_x_date = list(model = "Time model", exposure = c("Date", "lc_50m", "HxDate", held_fixed), covariates = c("Climate", "Landscape_forest", "River", terrain_nodes, "Unknown")),
  Habitat = list(model = "Additive model", exposure = c("lc_50m", held_fixed), covariates = c("Climate", "Landscape_forest", "Date", "River", terrain_nodes, "Unknown")),
  # Silvopasture within 300 m a joint exposure with habitat through their interaction node; forest within 300 m and distance to edge held fixed as in the habitat effect
  Habitat_x_ssp = list(model = "Habitat-by-silvopasture model", exposure = c("lc_50m", "ssp_300m", "HxSsp", "forest_300m", "Dist_forest"), covariates = c("Climate", "Landscape_forest", "Date", "River", terrain_nodes, "Unknown")))
cde_exposure <- function(dag, exposure, covariates) if ("Date" %in% exposure) union(exposure, intersect(covariates, descendants(dag, "Date"))) else exposure
valid_cde <- function(dag, exposure, covariates) {
  exposure <- cde_exposure(dag, exposure, covariates)
  isAdjustmentSet(with_exposure(dag, exposure), setdiff(covariates, exposure))
}
dag_time_checks <- expand_grid(Estimand = names(time_specs), Scenario = names(time_dags)) %>%
  mutate(Model = map_chr(Estimand, \(e) time_specs[[e]]$model),
         Model_covariates = map_chr(Estimand, \(e) paste(time_specs[[e]]$covariates, collapse = ", ")),
         check = map2(Estimand, Scenario, \(e, s) {
           spec <- time_specs[[e]]; dag <- time_dags[[s]]; nonspatial <- c(setdiff(spec$covariates, "Unknown"), "Farm")
           tibble(Valid_as_fitted = valid_cde(dag, spec$exposure, spec$covariates), Valid_without_terrain = valid_cde(dag, spec$exposure, setdiff(spec$covariates, terrain_nodes)),
                  Valid_nonspatial_farm = valid_cde(dag, spec$exposure, nonspatial),
                  # For the time estimands, beyond the covariates held fixed; "none needed" = the held-fixed covariates close every back-door path
                  Minimal_sets = adjustmentSets(with_exposure(dag, cde_exposure(dag, spec$exposure, spec$covariates)), type = "minimal") %>%
                    (\(sets) if (!length(sets)) "no valid set" else map_chr(sets, \(z) if (length(z)) paste(sort(z), collapse = ", ") else "none needed") %>% paste(collapse = " | "))())
         })) %>%
  unnest(check) %>%
  select(Estimand, Model, Scenario, Model_covariates, everything())
write_csv(dag_time_checks, "Derived/Excels/Other/DAG_time_checks.csv")
print(dag_time_checks, width = Inf)

# >Local tests ----
### The conditional independencies the time DAG implies among its measured nodes, tested as for the complex DAG (Pillai-trace tests, judged by effect size with the same thresholds)
# Unit: one row per location and year group (every implied claim conditions on the program, which changes within 88 of the 207 locations); claims whose other nodes are all constant within locations (farm, rainfall, elevation and the terrain nodes) are also tested on one row per location given the same set without the program (Estimate_location), so repeated year groups do not count as replicates; Elevation is the stacked list's (scaled) elevation, Slope log(1 + mean slope within 100 m) and TopoPos topographic position at 500 m (0 where relief < 3 m), both from the terrain script; Landscape_forest is canopy cover in the 300 m-1.5 km ring, as in the models (user, 2026-12-19; the whole 1.5 km disc contains the 300 m disc); Program is the sampling program (database) without its year group, so survey date still varies within a program (only two programs span two year groups each, so claims involving survey date carry little information); Farm is the farm name; River, Unknown and the latent nodes are unmeasured (the riparian label measures River only at forest points), and the habitat-by-date node is a function of its parents, so it is left out
landscape_ring <- read_csv(ring_covs_path, col_types = cols(Id_survey = "c", Year_grp = "c", Season = "c")) %>% filter(Radius_m == landscape_radius_m) %>% select(Id_survey, Year_grp, Season, Cover_pct_in300)
time_test_data <- occ_covs %>%
  left_join(forest_300, by = c("Id_survey", "Year_grp"), relationship = "many-to-one") %>%
  left_join(landscape_ring, by = c("Id_survey", "Year_grp", "Season"), relationship = "one-to-one") %>%
  group_by(Id_survey_no_dc, Year_grp) %>%
  summarise(Program = factor(first(Uniq_db)), Farm = factor(first(Farm_name)), Date = mean(Survey_date), lc_50m = first(Habitat), Climate = first(Tot_prec), Dist_forest = first(Dist_forest), ssp_300m = first(ssp), forest_300m = first(forest), Landscape_forest = mean(Cover_pct_in300), .groups = "drop") %>%
  mutate(Id_survey_no_dc = as.character(Id_survey_no_dc)) %>%
  left_join(distinct(occ_covs, Id_survey_no_dc = as.character(Id_survey_no_dc), Elevation = Elev), by = "Id_survey_no_dc", relationship = "many-to-one") %>%
  left_join(read_csv(terrain_path, col_types = cols(Id_survey_no_dc = "c")) %>% select(Id_survey_no_dc, Slope = Slope_deg, TopoPos = Tpi_500_m) %>% mutate(Slope = log1p(Slope)), by = "Id_survey_no_dc", relationship = "many-to-one") %>%
  select(-Year_grp) %>%
  as.data.frame()
stopifnot(!anyNA(time_test_data))
time_location_nodes <- names(time_test_data)[map_lgl(time_test_data, \(v) all(tapply(v, time_test_data$Id_survey_no_dc, n_distinct) == 1))]
time_test_locations <- distinct(time_test_data, Id_survey_no_dc, .keep_all = TRUE)
time_test_dag <- dagitty(paste0("dag{", paste(setdiff(time_arrows, str_subset(time_arrows, "HxDate")), collapse = "; "), "}"))
latents(time_test_dag) <- setdiff(names(time_test_dag), names(time_test_data))
time_ci_tests <- impliedConditionalIndependencies(time_test_dag) %>%
  map(\(ci) {
    rows <- if (all(c(ci$X, ci$Y, ci$Z) %in% time_location_nodes)) time_test_locations else time_test_data
    z_location <- setdiff(ci$Z, "Program")
    location_estimate <- if (all(c(ci$X, ci$Y, z_location) %in% time_location_nodes)) ciTest(ci$X, ci$Y, z_location, time_test_locations, type = "cis.pillai")[1, "estimate"] else NA
    ciTest(ci$X, ci$Y, ci$Z, rows, type = "cis.pillai") %>% remove_rownames() %>%
      mutate(Claim = paste0(ci$X, " _||_ ", ci$Y, if (length(ci$Z)) paste0(" | ", paste(ci$Z, collapse = ", "))), Rows = nrow(rows), Estimate_location = round(location_estimate, 3))
  }) %>%
  list_rbind() %>%
  select(Claim, Rows, everything()) %>%
  rename(Lower = `2.5%`, Upper = `97.5%`, P_value = p.value, Estimate = estimate) %>%
  mutate(across(c(Lower, Upper), \(x) if_else(Lower == Upper, NA, x)),
         Dependence = case_when(abs(Estimate) >= ci_effect_large ~ "Substantial", abs(Estimate) >= ci_effect_small ~ "Weak", .default = "Negligible"),
         across(c(Estimate, Lower, Upper), \(x) round(x, 3)), P_value = signif(P_value, 3)) %>%
  arrange(desc(abs(Estimate)))
write_csv(time_ci_tests, "Derived/Excels/Other/DAG_time_local_tests.csv")
print(time_ci_tests)
time_ci_plot <- ggplot(time_ci_tests, aes(x = Estimate, y = fct_reorder(Claim, abs(Estimate)), colour = Dependence)) +
  annotate("rect", xmin = -ci_effect_small, xmax = ci_effect_small, ymin = -Inf, ymax = Inf, alpha = 0.15) +
  geom_vline(xintercept = c(-ci_effect_large, ci_effect_large), linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = 0) +
  geom_pointrange(aes(xmin = Lower, xmax = Upper)) +
  scale_colour_manual(values = c(Negligible = "grey40", Weak = "#E69F00", Substantial = "#D55E00")) +
  labs(x = "Conditional dependence (partial correlation or Pillai analogue)", y = NULL)
ggsave("Figures/DAGs/dag_time_local_tests.png", time_ci_plot, width = 10, height = 0.3 * nrow(time_ci_tests) + 1.5, bg = "white")
print(time_ci_plot)

# >Plot ----
# The time model's estimand in the main scenario: the effect of survey date within each habitat (effect modification, Nilsson et al. 2021: habitat modifies the date effect but its own effect is not the target, so it need not be identified), nodes colored by their role; topographic position is a held-fixed mediator of date (through the program); elevation is drawn as adjusted for, like rainfall, through its within-farm deviation with rainfall and the spatial factors standing in for its between-farm part
time_labels <- c(report_labels, Date = "Survey date", HxDate = "Habitat x\nsurvey date", Program = "Site\nselection", Farm = "Farm (incl.\nmanagement)", Habitat_structure = "Habitat\nstructure", Period_shock = "Period\nshock", River = "River", Elevation = "Elevation", Slope = "Slope", TopoPos = "Topographic\nposition", HxSsp = "Habitat x\nsilvopasture\nwithin 300 m")
time_coords <- tribble(
  ~name, ~x, ~y,
  "Program", 0, 6.2, "Farm", 2.4, 6.4, "Climate", 4.8, 6.4, "Unknown", 7.2, 5.8,
  # Survey date between the program-habitat column and the Program -> River arrow, so neither runs through its box
  "Date", 0.45, 3.6, "Period_shock", 1.8, 4.9, "Habitat_structure", 3.6, 5, "HxDate", 2.2, 2.6,
  "lc_50m", 0, 1, "River", 2.4, -0.4, "ssp_300m", 4.4, 3.3, "forest_300m", 4.4, 1.6,
  "Landscape_forest", 6, 4.3, "Dist_forest", 6, 0.4, "Biodiversity", 8.2, 2.4,
  "Elevation", 6, 7.4, "Slope", 4.2, -1.8, "TopoPos", 7, -1.8, "HxSsp", 5.8, 2.8)
time_role_colors <- c(role_colors, "Effect modifier, adjusted for" = "#C9B3E6")
# No title: the report's caption describes the figure
dag_time_plot <- plot_model_dag(time_dags$Main, time_specs$Time_within_habitat, title = NULL,
                                coords = time_coords, labels = time_labels, xlim = c(-0.7, 8.9), ylim = c(-2.5, 8), extra_roles = c(lc_50m = "Effect modifier, adjusted for", TopoPos = "Mediator, held fixed"), colors = time_role_colors)
ggsave("Figures/DAGs/dag_time.png", dag_time_plot, width = 12, height = 8.5, bg = "white")
print(dag_time_plot)

# >Simplified DAG for the manuscript ----
### The main text's diagram, reduced from the time DAG to the habitat effect (the additive model's estimand: local habitat with silvopasture and forest within 300 m and distance to the forest edge held fixed); the time and habitat-by-silvopasture questions keep the same adjusted confounders and are described in the text (user, 2026-12-21: no interaction nodes and no per-model table in the main figure; the full diagram goes to the supplement)
# Rule (user, 2026-12-20): a node enters only if it changes the minimal adjustment set, so habitat structure and the period shock (their paths fold into the arrows from habitat and survey date to occupancy), slope (its paths close through elevation and the land-cover covariates) and farm (measured but not adjusted; its arrows fold into the unmeasured sampling program's, which gains arrows to silvopasture and forest within 300 m) are left out, and elevation and precipitation share one node (r = 0.89; the models carry precipitation and the within-farm elevation deviation); survey date stays, since its path through the program makes it part of the set; the checks below confirm that the simplified graph and the full graph agree that the models' set is valid and that every covariate in it is needed
simple_main_arrows <- c(
  "Date -> Program", "Date -> Biodiversity",
  "Program -> lc_50m", "Program -> ssp_300m", "Program -> forest_300m", "Program -> Dist_forest", "Program -> Climate", "Program -> River", "Program -> Landscape_forest", "Program -> Unknown", "Program -> TopoPos",
  "Climate -> ssp_300m", "Climate -> forest_300m", "Climate -> Landscape_forest", "Climate -> TopoPos", "Climate -> Biodiversity",
  "lc_50m -> ssp_300m", "lc_50m -> forest_300m", "lc_50m -> Dist_forest", "lc_50m -> Biodiversity",
  "forest_300m -> Dist_forest", "forest_300m -> Biodiversity", "ssp_300m -> Biodiversity", "Landscape_forest -> Biodiversity", "Dist_forest -> Biodiversity",
  "Unknown -> ssp_300m", "Unknown -> forest_300m", "Unknown -> Landscape_forest", "Unknown -> Biodiversity",
  "River -> lc_50m", "River -> forest_300m", "River -> ssp_300m", "River -> Biodiversity",
  "TopoPos -> lc_50m", "TopoPos -> forest_300m", "TopoPos -> Landscape_forest", "TopoPos -> Dist_forest", "TopoPos -> River", "TopoPos -> Biodiversity")
dag_simple_main <- make_time_dag(simple_main_arrows)
## The habitat estimand and the models' covariates; Climate stands for precipitation and elevation together in the simplified graph, so in the full graph dropping it drops both
simple_spec <- list(exposure = c("lc_50m", held_fixed), covariates = c("Climate", "Landscape_forest", "Date", "River", "TopoPos", "Unknown"))
full_covariates <- \(covs) if ("Climate" %in% covs) c(covs, "Elevation") else covs
dag_simple_checks <- tibble(Dropped = c("none", simple_spec$covariates)) %>%
  mutate(covs = map(Dropped, \(d) setdiff(simple_spec$covariates, d)),
         Valid_simple = map_lgl(covs, \(z) isAdjustmentSet(with_exposure(dag_simple_main, simple_spec$exposure), z)),
         Valid_full = map_lgl(covs, \(z) isAdjustmentSet(with_exposure(time_dags$Main, simple_spec$exposure), full_covariates(z)))) %>%
  select(-covs)
write_csv(dag_simple_checks, "Derived/Excels/Other/DAG_simple_main_checks.csv")
print(dag_simple_checks)
# The simplified graph must agree with the full graph: the set valid, and invalid with any one covariate dropped
stopifnot(identical(dag_simple_checks$Valid_simple, dag_simple_checks$Valid_full), dag_simple_checks$Valid_simple[1], !any(dag_simple_checks$Valid_simple[-1]))
## Plot
simple_main_labels <- c(Date = "Survey date", Program = "Site\nselection", Climate = "Elevation\n(& climate)", TopoPos = "Topographic\nposition", report_labels)
simple_main_coords <- tribble(
  ~name, ~x, ~y,
  "Date", 0, 5.6, "Program", 2.2, 6.8, "Climate", 5.2, 6.8, "Unknown", 8.2, 5.6,
  "lc_50m", 0, 2.2, "ssp_300m", 2.1, 3.9, "forest_300m", 3.6, 1.7, "Landscape_forest", 6.8, 4.1,
  "Dist_forest", 5.4, 0.8, "River", -0.2, -0.2, "TopoPos", 7.4, -1.4, "Biodiversity", 9, 2.2)
dag_simple_main_plot <- plot_model_dag(dag_simple_main, list(exposure = "lc_50m", covariates = simple_spec$covariates), held = held_fixed, title = NULL,
                                       coords = simple_main_coords, labels = simple_main_labels, xlim = c(-0.7, 9.7), ylim = c(-2, 7.4), colors = role_colors[names(role_colors) != "Not adjusted"])
ggsave("Figures/DAGs/dag_simple_main.png", dag_simple_main_plot, width = 10, height = 7, bg = "white")
print(dag_simple_main_plot)


# Interaction DAG ---------------------------------------------------------
# >Attia et al (2022) -----------------------------------------------------
# Specify relationships using Attia et al (2022) notation
idag <- dagitty('
dag {

  bb = "-.5,-.5,.5,.5"

  Time 
  lc_50m
  timeXlc_50m [exposure]
  Biodiversity      [outcome, pos="0,-0.45"]

  Time -> lc_50m
  Time -> timeXlc_50m
  lc_50m -> timeXlc_50m
  Time -> Biodiversity
  lc_50m -> Biodiversity
  timeXlc_50m -> Biodiversity
}
')
plot(idag, node.names = c("timeXlc_50m" = "Time x Local LC"), cex = 1.6)
adjustmentSets(idag)

# Specify relationships - Short term rainfall could be an important variable
# Sampling acts as a confounder on the interaction of timeXlc_50m, because it influences the chance of seeing pasture and SSP in later years (after 2019), and also indirectly influences biodiversity through the observation process
idag_complex <- dagify(
  Biodiversity_obs ~ Biodiversity + Obs_skill,
  Obs_skill ~ Sampling,
  Biodiversity ~ lc_50m + ssp_300m + Climate + Landscape_forest + Unknown + timeXlc_50m + Landscape_forestXlc_50m + climateXlc_50m + Time, #Time_since_planting  + Elevation
  timeXlc_50m ~ Time + lc_50m + Sampling,
  Landscape_forestXlc_50m ~ Landscape_forest + lc_50m, 
  climateXlc_50m ~ Climate + lc_50m,
  lc_50m ~ Time + Farmer_values + Sampling, 
  ssp_300m ~ Climate + Farmer_values + Unknown,
  Landscape_forest ~ Farmer_values + Time + Climate,
  Sampling ~ Time,
  Unknown ~ Spatial_auto,
  exposure = c("timeXlc_50m"), # "Landscape_forestXlc_50m"
  outcome = "Biodiversity" #,
  #latent = Sampling
)

# Adjustment set - Remove latent variables to see
adjustmentSets(idag_complex, type = "minimal") 

# Plot
tidy_dagitty(idag_complex, layout = "fr") %>% 
  ggdag_status(text_col = "black",
               text = TRUE, 
               edge_type = "link_arc",
               node_size = 20,
               text_size = 3, 
               stylized = TRUE) + 
  theme_dag() + 
  guides(fill = "none", color = "none")

# >Nilsson et al (2021) ---------------------------------------------------
# Specify relationships using Nilsson et al (2021) notation (delta Y)
idag <- dagify(
  Change_Biodiv_LC ~ Climate + Landscape_forest + Time_since_planting,  
  Landscape_forest ~ Farmer_values,
  # Exposure = the modifier of the land-cover effect (as the Landscape_forestXlc_50m option above); adjustmentSets() needs one
  exposure = "Landscape_forest",
  outcome = "Change_Biodiv_LC",
  latent = c("Farmer_values") 
)
# Adjustment set - Remove latent variables to see
adjustmentSets(idag, type = "minimal") 

# Plot
tidy_dagitty(idag, layout = "fr") %>% 
  ggdag_status(text_col = "black",
               text = TRUE, 
               edge_type = "link_arc",
               node_size = 20,
               text_size = 3, 
               stylized = TRUE) + 
  theme_dag() + 
  guides(fill = "none", color = "none")

# All variables ------------------------------------------------------------
# Mathilde biases also include my biases, like that I know Meta better then other regions
# Climatic_extremes would be like strong El niño years, drought, etc. whereas climate refers more generally to fact that warmer & wetter tends to have higher species richness
# TIME - refer back to models in proposal
dag_phd <- dagify(
  Biodiv_Traits ~ Local_LC + Landscape_LC + Climate + Climatic_extremes + Elevation + Species_Biases + Planted_tree_species + Time_since_planting + Habitat_structure,
  Species_Biases ~ Detection + species_misID,
  Detection ~ Observer + Habitat + Weather,
  Local_LC ~~ GE_image, 
  Local_LC ~ Mathilde_biases, #Add + Planted_tree_species to illustrate a fork
  Landscape_LC ~ Brandt_raster, 
  GE_image ~ Clouds, 
  GE_image ~ Image_dates,
  labels = c("Biodiv_Traits" = "Biodiversity or \nTraits",
             "GE_image" = "Google \n Earth Image", 
             "species_misID" = "species \nmisidentification", 
             "Local_LC" = "Local \n landcover",
             "Landscape_LC" = "Landscape \n landcover"),
  exposure = "Local_LC", #
  outcome = "Biodiv_Traits",
  latent = c("species_misID", "Mathilde_biases", "Habitat_structure")
)
#impliedConditionalIndependencies(dag_phd)
adjustmentSets(dag_phd, type = "minimal", effect = "direct") #This means I don't need to include any of these in the model? 

tidy_dag_phd <- tidy_dagitty(dag_phd, layout = "fr") %>% 
  mutate(label = ifelse(is.na(label), str_replace_all(name, "_", "\n"), label), 
         #Manually create "status" column
         Status = case_when(
           name == "Local_LC" ~ "Exposure", #
           name == "Biodiv_Traits" ~ "Outcome",
           name %in% c("species_misID", "Mathilde_biases", "Habitat_structure") ~ "Latent"
         ))

# Using ggdag package
set.seed(123)
ggdag_status(tidy_dag_phd, text_col = "black",
             use_labels = "label",
             text = FALSE, 
             edge_type = "link_arc",
             node_size = 20,
             text_size = 3, 
             stylized = TRUE) + 
  theme_dag() + 
  guides(fill = "none", color = "none")

# Or for additional customizability 
set.seed(123)
ggplot(data = tidy_dag_phd, aes(x = x, y = y, xend = xend, yend = yend)) +
  geom_dag_node(aes(color = Status)) +
  geom_dag_label_repel(aes(label = label), force = 10) + # Tried the padding arguments but didn't have luck 
  geom_dag_edges(curvature = 0) +
  theme_dag() +
  guides(fill = "none", color = "none")

