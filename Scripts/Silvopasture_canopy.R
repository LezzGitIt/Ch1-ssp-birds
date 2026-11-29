## PhD birds in silvopastoral landscapes ##
# Canopy-weighted silvopasture cover within 300 m (and within the 50 m disc) of each point count, the canopy-weighted polygons of each land-cover layer before cropping to the buffers (for the gridded predictions), the land-cover composition of each 50 m disc by class (forest, pasture, live fence, dispersed trees, other), and the number of digitized isolated trees within 300 m, from the digitized Meta land-cover polygons; the area-based silvopasture cover (ssp) counts a sparse dispersed-tree stand like a dense one, which overstates dispersed-tree canopy about threefold.

### Canopy weights by silvopasture type (user, 2026-11-23; revised 2026-11-26): dispersed-tree stands at their imagery-based tree cover (trees_perc), isolated-tree crowns (points buffered 4 m) at 100%, intensive silvopasture at 85%, live fences by type (tree T and untyped 70%, shrub S 30%, F 100%; S fences are buffered 2 m each side, the others 5 m, in Farm_diversity's land-cover extraction), forage banks excluded (0%).
### Each land-cover period's polygons are matched to the surveys as Farm_diversity's landscape-metrics script matches its ssp (the 'middle' layer by default, overwritten by the 'past' and 'ubc' layers in their data year, gaps filled from the same point's other years), and the area-based ssp is carried through the same steps as a check that the mapping is reproduced.

# Load libraries ----
library(sf)
library(tidyverse)
library(readxl)
library(cowplot)
ggplot2::theme_set(cowplot::theme_cowplot())

# Configuration ----
Lc_dir <- "../Farm_diversity/Derived/Geospatial/shp/R_processed"
Lsm_dir <- "../Farm_diversity/Derived/Excels/Lsm"
Wrangling_dir <- "../Ssp-bird-data-wrangling/Derived/"
## Point-digitized isolated trees (one layer for all periods and regions, no date attribute)
Trees_path <- "../../Mentorship/Digitization_Mathilde/Final_docs/final_shp_for_natalia/current_docs/individual_trees_final"
Lc_periods <- c("middle", "past", "ubc")
Buffer_m <- 300
## The habitat-conversion scenarios that convert a point's own disc need the canopy-weighted silvopasture inside it
Disc_m <- 50
Crown_radius_m <- 4
## A dispersed-tree polygon counts as an isolated-tree crown when it has no trees_perc (crowns, crown fragments and pairs of crowns merged during snapping, 72-110 m2, 50-99% inside the crown buffers) or when at least this share of it lies within the crown radius of a digitized tree (crowns in the 'ubc' layer inherit the trees_perc of the polygon they were cut from)
Crown_min_share <- 0.99
Canopy_weights <- c(silvopast = 0.85, forbanks = 0)
## Live fences by Fence_type, set in Farm_diversity's land-cover extraction for the line-digitized fences (untyped lines are T there); live fences digitized as polygons carry no type and also count as T
Fence_weights <- c(T = 0.7, S = 0.3, F = 1)
Out_csv <- "Derived/Excels/Ssp_canopy_by_survey.csv"
Trees_csv <- "Derived/Excels/Isolated_trees_by_location.csv"
## Polygons with their canopy weights, for the 50 m grid of local land cover
Polys_out <- "Derived/Geospatial/Lc_polys_canopy_meta.gpkg"
## Each layer before it was cropped to the buffers and snapped (written by Farm_diversity's land-cover extraction script), kept where it touches a Meta point's 300 m buffer, with its canopy weights
Uncropped_out <- "Derived/Geospatial/Lc_uncropped_canopy_meta.gpkg"
## The 50 m disc composition of every point in every land-cover layer, to flag points whose land cover changed between layers
Disc_layer_csv <- "Derived/Excels/Disc_composition_by_layer.csv"
Fig_dir <- "Figures/Silvopasture_canopy"
dir.create(Fig_dir, showWarnings = FALSE)

# Functions ----
## Canopy weight of each polygon (0-1): non-silvopasture 0; isolated-tree crowns 1 (a dispersed-tree polygon without trees_perc, or at least Crown_min_share of it within the crowns of the digitized trees); other dispersed-tree stands trees_perc / 100; live fences from Fence_weights by their Fence_type, or a live-fence polygon's trees_perc / 100 where one is given; intensive silvopasture and forage banks from Canopy_weights. Polys needs Poly_id, Area_m2, lc_typ, lc_typ2, trees_perc and Fence_type; returns its attributes with Crown_m2, Crown and Canopy_weight
polygon_canopy_weights <- function(polys, crowns) {
  crown_share <- polys |>
    filter(lc_typ == "distrees") |>
    st_make_valid() |>
    st_intersection(crowns) |>
    mutate(Crown_m2 = as.numeric(st_area(geom))) |>
    st_drop_geometry() |>
    summarise(Crown_m2 = sum(Crown_m2), .by = Poly_id)
  out <- polys |>
    st_drop_geometry() |>
    left_join(crown_share, by = "Poly_id") |>
    mutate(Crown = lc_typ == "distrees" & (is.na(trees_perc) | coalesce(Crown_m2 / Area_m2, 0) >= Crown_min_share),
           Canopy_weight = case_when(lc_typ2 != "ssp" ~ 0, Crown ~ 1, lc_typ == "distrees" ~ trees_perc / 100, lc_typ == "livefence" ~ coalesce(trees_perc / 100, Fence_weights[coalesce(Fence_type, "T")]), .default = Canopy_weights[lc_typ]))
  stopifnot(!anyNA(out$Canopy_weight))
  out
}

# Load data ----
Polys <- map(Lc_periods, \(p) st_read(file.path(Lc_dir, paste0("Snapped_", p, ".gpkg")), quiet = TRUE) |> select(Id_survey, Department, lc_typ, lc_typ2, trees_perc, Fence_type) |> mutate(Lc_period = p)) |>
  bind_rows() |>
  filter(Department == "Meta") |>
  mutate(Poly_id = row_number(), Area_m2 = as.numeric(st_area(geom)))
Trees <- st_read(Trees_path, quiet = TRUE) |> st_transform(st_crs(Polys))
Pc_locs <- st_read(paste0(Wrangling_dir, "Geospatial/shp/Pc_locs_dc.gpkg"), quiet = TRUE) |>
  filter(Department == "Meta") |>
  st_transform(st_crs(Polys))

# Canopy-weighted ssp ----
## The 4 m crowns of the digitized isolated trees
Crowns <- st_union(st_buffer(Trees, Crown_radius_m + 0.05))
Poly_weights <- polygon_canopy_weights(Polys, Crowns)
cat("Dispersed-tree polygons by crown status and trees_perc:\n"); print(count(filter(Poly_weights, lc_typ == "distrees"), Lc_period, Crown, Missing_trees_perc = is.na(trees_perc)))

## Shares of all digitized area within the 300 m buffer (%), as the landscape metrics' ssp is a share of the digitized landscape
Ssp_period <- Poly_weights |>
  summarise(Ssp_area_poly = 100 * sum(Area_m2 * (lc_typ2 == "ssp")) / sum(Area_m2),
            Ssp_cw = 100 * sum(Area_m2 * Canopy_weight) / sum(Area_m2),
            Crown_pct = 100 * sum(Area_m2 * Crown) / sum(Area_m2),
            Stand_pct = 100 * sum(Area_m2 * (lc_typ == "distrees" & !Crown)) / sum(Area_m2),
            N_small_stands = sum(lc_typ == "distrees" & !Crown & Area_m2 < 500),
            Area_m2_300 = sum(Area_m2), Cw_m2_300 = sum(Area_m2 * Canopy_weight), .by = c(Lc_period, Id_survey))

## The same shares within the Disc_m disc around each point count, from the polygons of that point's own buffer
Discs <- st_buffer(select(Pc_locs, Disc_id = Id_survey), Disc_m)
Ssp_disc_period <- Polys |>
  select(Poly_id, Lc_period, Id_survey) |>
  st_make_valid() |>
  st_intersection(Discs) |>
  filter(Id_survey == Disc_id) |>
  mutate(Disc_m2 = as.numeric(st_area(geom))) |>
  st_drop_geometry() |>
  left_join(select(Poly_weights, Poly_id, lc_typ, lc_typ2, Crown, Canopy_weight), by = "Poly_id", relationship = "many-to-one") |>
  summarise(Ssp_area_poly_50 = 100 * sum(Disc_m2 * (lc_typ2 == "ssp")) / sum(Disc_m2), Ssp_cw_50 = 100 * sum(Disc_m2 * Canopy_weight) / sum(Disc_m2),
            Forest_50 = 100 * sum(Disc_m2 * (lc_typ2 == "forest")) / sum(Disc_m2), Pasture_50 = 100 * sum(Disc_m2 * (lc_typ2 == "intpast")) / sum(Disc_m2), Other_50 = 100 * sum(Disc_m2 * (lc_typ2 == "other")) / sum(Disc_m2),
            Lf_50 = 100 * sum(Disc_m2 * (lc_typ == "livefence")) / sum(Disc_m2), Iss_50 = 100 * sum(Disc_m2 * (lc_typ == "silvopast")) / sum(Disc_m2), Forbank_50 = 100 * sum(Disc_m2 * (lc_typ == "forbanks")) / sum(Disc_m2),
            Dt_area_50 = 100 * sum(Disc_m2 * (lc_typ == "distrees")) / sum(Disc_m2), Dt_cw_50 = 100 * sum(Disc_m2 * (lc_typ == "distrees") * Canopy_weight) / sum(Disc_m2), Crown_50 = 100 * sum(Disc_m2 * Crown) / sum(Disc_m2),
            Area_m2_50 = sum(Disc_m2), Cw_m2_50 = sum(Disc_m2 * Canopy_weight), .by = c(Lc_period, Id_survey))
## Canopy-weighted silvopasture in the ring from Disc_m out to Buffer_m (%), i.e. the land cover around the point count without the point's own disc (user, 2026-11-28: the covariate for future fits), from the canopy-weighted areas of the buffer minus those of the disc cut from the same polygons
Ssp_period <- left_join(Ssp_period, Ssp_disc_period, by = c("Lc_period", "Id_survey"), relationship = "one-to-one") |>
  mutate(Ssp_cw_ring = 100 * (Cw_m2_300 - Cw_m2_50) / (Area_m2_300 - Area_m2_50)) |>
  select(-c(Area_m2_300, Cw_m2_300, Area_m2_50, Cw_m2_50))
stopifnot(!anyNA(Ssp_period$Ssp_cw_50))
## The disc classes partition each disc, and live fences, dispersed trees, intensive silvopasture and forage banks partition its silvopasture
stopifnot(max(abs(with(Ssp_period, Forest_50 + Pasture_50 + Other_50 + Ssp_area_poly_50) - 100)) < 1e-6, max(abs(with(Ssp_period, Lf_50 + Dt_area_50 + Iss_50 + Forbank_50) - Ssp_period$Ssp_area_poly_50)) < 1e-6)

## Polygons with their canopy weights, one layer for all periods
Polys |>
  select(Poly_id, Lc_period, Id_survey, lc_typ, lc_typ2, trees_perc, Fence_type) |>
  left_join(select(Poly_weights, Poly_id, Crown, Canopy_weight), by = "Poly_id", relationship = "one-to-one") |>
  st_write(Polys_out, delete_dsn = TRUE, quiet = TRUE)
## Each uncropped layer where it touches a Meta point's 300 m buffer, with its canopy weights; the source feature id (lc_id), imagery date and data year are kept so polygons can be traced back to the digitized layers when editing them
# In the 'ubc' and 'past' layers the individual trees were intersected with the polygons first, so a tree's own lc_id arrives as lc_id_2 (and the polygon it sits in as lc_id_1)
Uncropped <- map(Lc_periods, \(p) st_read(file.path(Lc_dir, paste0("Uncropped_", p, ".gpkg")), quiet = TRUE) |>
                   mutate(lc_id = coalesce(lc_id, if ("lc_id_2" %in% names(pick(everything()))) lc_id_2 else NA_character_), Lc_period = p, data_year = as.character(data_year)) |>
                   select(lc_typ, lc_typ2, trees_perc, Fence_type, lc_id, image_date, data_year, Lc_period)) |>
  bind_rows() |>
  st_transform(st_crs(Polys)) |>
  st_make_valid() |>
  st_filter(st_union(st_buffer(Pc_locs, Buffer_m))) |>
  mutate(Poly_id = row_number(), Area_m2 = as.numeric(st_area(geom)))
Uncropped |>
  select(Poly_id, Lc_period, lc_typ, lc_typ2, trees_perc, Fence_type, lc_id, image_date, data_year) |>
  left_join(select(polygon_canopy_weights(Uncropped, Crowns), Poly_id, Crown, Canopy_weight), by = "Poly_id", relationship = "one-to-one") |>
  st_write(Uncropped_out, delete_dsn = TRUE, quiet = TRUE)

Ssp_period |>
  select(Lc_layer = Lc_period, Id_survey, Ssp_area_poly_50, Ssp_cw_50, Forest_50, Pasture_50, Other_50, Lf_50, Iss_50, Forbank_50, Dt_area_50, Dt_cw_50, Crown_50) |>
  mutate(across(where(is.numeric), \(x) round(x, 3))) |>
  arrange(Id_survey, Lc_layer) |>
  write_csv(Disc_layer_csv)

# Match periods to surveys ----
## The landscape-metrics tables give each period's ssp at 300 m and the data year its layer applies to ('past' and 'ubc' only)
Lsm_300 <- map(Lc_periods, \(p) read_excel(list.files(Lsm_dir, pattern = paste0("Lsm_df_", p), full.names = TRUE)) |> filter(buffer == Buffer_m) |> select(Id_survey, ssp, any_of("data_year")) |> mutate(Lc_period = p)) |>
  bind_rows() |>
  inner_join(Ssp_period, by = c("Lc_period", "Id_survey"))
Lsm_l <- split(Lsm_300, Lsm_300$Lc_period) |> map(\(d) rename(d, Lc_layer = Lc_period) |> rename(any_of(c(Year = "data_year"))))
Disc_cols <- c("Forest_50", "Pasture_50", "Other_50", "Lf_50", "Iss_50", "Forbank_50", "Dt_area_50", "Dt_cw_50", "Crown_50")
## Lc_layer records which land-cover layer each survey takes its values from
Cw_cols <- c("ssp", "Ssp_area_poly", "Ssp_cw", "Crown_pct", "Ssp_area_poly_50", "Ssp_cw_50", "Ssp_cw_ring", Disc_cols, "Lc_layer")
Event_covs_pcs <- read_csv(paste0(Wrangling_dir, "Excels/Event_covs_pcs.csv"), show_col_types = FALSE)
Event_ssp <- reduce(Lsm_l[c("ubc", "past")], \(acc, d) rows_update(acc, d, by = c("Id_survey", "Year"), unmatched = "ignore"),
                    .init = Event_covs_pcs |> select(Id_survey, Id_survey_no_dc, Year_grp, Year) |> left_join(select(Lsm_l$middle, -Year), by = "Id_survey")) |>
  group_by(Id_survey) |>
  fill(all_of(Cw_cols)) |>
  ungroup() |>
  group_by(Id_survey_no_dc) |>
  arrange(Year, .by_group = TRUE) |>
  fill(all_of(Cw_cols)) |>
  ungroup() |>
  distinct(Id_survey, Year_grp, across(all_of(Cw_cols))) |>
  filter(!is.na(ssp))

## Check: the area-based ssp carried through these steps equals the one the models use, one value per point and year-group
Lsm_used <- read_csv("../Farm_diversity/Derived/Excels/Event_covs_lsm.csv", show_col_types = FALSE) |> distinct(Id_survey, Year_grp, ssp)
Ssp_check <- inner_join(Event_ssp, Lsm_used, by = c("Id_survey", "Year_grp"), suffix = c("", "_used"), relationship = "one-to-one")
stopifnot(nrow(Ssp_check) == nrow(Event_ssp), isTRUE(all.equal(Ssp_check$ssp, Ssp_check$ssp_used)))
cat("Area-based ssp from the polygons vs the landscape-metrics (raster) ssp: r =", round(cor(Event_ssp$ssp, Event_ssp$Ssp_area_poly), 4), ", max abs difference", round(max(abs(Event_ssp$ssp - Event_ssp$Ssp_area_poly)), 2), "points\n")

# Isolated trees within 300 m ----
## One count per point count, as the tree layer has no date
Tree_counts <- Pc_locs |>
  mutate(Tree_n = lengths(st_is_within_distance(geom, Trees, dist = Buffer_m))) |>
  st_drop_geometry() |>
  as_tibble() |>
  select(Id_survey, Id_group, Institution_name, Tree_n) |>
  arrange(Id_survey)
write_csv(Tree_counts, Trees_csv)

# Export ----
Event_ssp |>
  left_join(select(Tree_counts, Id_survey, Tree_n), by = "Id_survey", relationship = "many-to-one") |>
  select(Id_survey, Year_grp, ssp, Ssp_area_poly, Ssp_cw, Crown_pct, Ssp_area_poly_50, Ssp_cw_50, Tree_n, all_of(Disc_cols), Lc_layer, Ssp_cw_ring) |>
  mutate(across(c(Ssp_area_poly, Ssp_cw, Crown_pct, Ssp_area_poly_50, Ssp_cw_50, Ssp_cw_ring, all_of(Disc_cols)), \(x) round(x, 3))) |>
  arrange(Id_survey, Year_grp) |>
  write_csv(Out_csv)

# Figures ----
## Canopy-weighted vs area-based ssp, one point per point count and year-group
Cw_plot <- ggplot(Event_ssp, aes(ssp, Ssp_cw)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(alpha = 0.4) +
  labs(x = "Silvopasture cover within 300 m, area-based (%)", y = "Silvopasture canopy cover within 300 m (%)")
ggsave(file.path(Fig_dir, "Ssp_canopy_vs_area.png"), Cw_plot, width = 6, height = 5.5, bg = "white")
print(Cw_plot)

## Isolated-tree count by farm, one value per location (farms surveyed by several institutions carry one Id_group per institution, so the farm is Id_group without its institution prefix), raw and per 10 ha of pasture within 300 m (pasture share averaged over the location's year-groups), to look for farms digitized differently: trees are left standing in pasture, so a farm with much pasture but few digitized trees suggests trees drawn as stands or not drawn
Buffer_ha <- pi * Buffer_m^2 / 1e4
Tree_locs <- read_csv("../Farm_diversity/Derived/Excels/Event_covs_lsm.csv", show_col_types = FALSE) |>
  distinct(Id_survey, Year_grp, intpast) |>
  summarise(Pasture_pct = mean(intpast), .by = Id_survey) |>
  right_join(Tree_counts, by = "Id_survey") |>
  ## Dispersed-tree stands (crowns excluded) averaged over the land-cover periods: share of the 300 m buffer and number of stands < 500 m2, the other way a digitizer could have drawn isolated trees
  left_join(summarise(Ssp_period, Stand_pct = mean(Stand_pct), N_small_stands = mean(N_small_stands), .by = Id_survey), by = "Id_survey") |>
  left_join(distinct(read_csv(paste0(Wrangling_dir, "Excels/Site_covs.csv"), show_col_types = FALSE), Id_survey_no_dc, Habitat), by = join_by(Id_survey == Id_survey_no_dc)) |>
  mutate(Location = str_remove(Id_survey, "^[A-Z]+-"), Farm = str_remove(Id_group, "^[A-Z]+-")) |>
  filter(!is.na(Pasture_pct)) |>
  summarise(Tree_n = first(Tree_n), Pasture_pct = mean(Pasture_pct), Stand_pct = mean(Stand_pct, na.rm = TRUE), N_small_stands = mean(N_small_stands, na.rm = TRUE), .by = c(Farm, Location)) |>
  mutate(Trees_per_10ha_pasture = if_else(Pasture_pct > 0, Tree_n / (Buffer_ha * Pasture_pct / 100) * 10, NA_real_),
         Program = if_else(str_starts(Farm, "AD"), "Distance farms (GAICA)", "Monitoring farms"))
Tree_farm_plot <- Tree_locs |>
  mutate(Farm = fct_reorder(Farm, Tree_n, median)) |>
  pivot_longer(c(Tree_n, Trees_per_10ha_pasture), names_to = "Measure", values_to = "Value") |>
  mutate(Measure = recode(Measure, Tree_n = "Digitized isolated trees within 300 m", Trees_per_10ha_pasture = "Per 10 ha of pasture within 300 m")) |>
  ggplot(aes(Value, Farm, colour = Program)) +
  geom_boxplot(outlier.shape = NA, colour = "grey60") +
  geom_jitter(height = 0.15, width = 0, alpha = 0.7) +
  facet_wrap(~Measure, scales = "free_x") +
  labs(x = NULL, y = NULL, colour = NULL) +
  theme(legend.position = "top")
ggsave(file.path(Fig_dir, "Isolated_trees_by_farm.png"), Tree_farm_plot, width = 10, height = 7, bg = "white")
print(Tree_farm_plot)

# Report ----
cat("\nIsolated trees within 300 m, by farm (one value per location):\n")
Tree_locs |>
  summarise(Trees_per_10ha_pasture = round(10 * sum(Tree_n) / sum(Buffer_ha * Pasture_pct / 100), 1), N_locs = n(), Median = median(Tree_n), Max = max(Tree_n), Share_zero = round(mean(Tree_n == 0), 2), Pasture_pct = round(median(Pasture_pct)), Stand_pct = round(median(Stand_pct), 1), Small_stands = round(median(N_small_stands), 1), .by = c(Program, Farm)) |>
  arrange(Trees_per_10ha_pasture) |>
  print(n = Inf, width = Inf)
cat("\nCanopy-weighted vs area-based ssp: r =", round(cor(Event_ssp$ssp, Event_ssp$Ssp_cw), 3), "; mean", round(mean(Event_ssp$Ssp_cw), 2), "vs", round(mean(Event_ssp$ssp), 2), "%\n")
