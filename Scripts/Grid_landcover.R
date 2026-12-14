## PhD birds in silvopastoral landscapes ##
# Local land cover for the gridded predictions: the land-cover composition of each surveyed point count's 50 m disc by field habitat, how well that composition (plus where live fences, dispersed trees and forest lie relative to the centre) recovers the field habitat with several classifiers, a hexagonal grid over the digitized 300 m buffers whose cells carry the same descriptors and a habitat label with its probability, and a Google Earth file of the surveyed points worth re-checking.

### Every surveyed row takes its disc and centre distances from the land-cover crop of its point's 300 m buffer in the layer its survey year was matched to by the silvopasture-canopy script (Lc_layer: 'middle' by default, 'past' or 'ubc' in their data years), as the model's other land-cover covariates do.
### The grid shows one landscape, read once from the uncropped, unsnapped layers (each layer was digitized once, then cropped to every buffer and each crop snapped on its own, so overlapping crops differ by boundary slivers): the 'ubc' layer where it exists, else 'middle'. Hexagons have the area of the 50 m point-count disc (7,854 m2; 55 m side, 95 m between opposite edges), and cells at least 95% digitized are kept.
### Distance to the forest edge from a centre follows Farm_diversity's landscape-metrics definition: negative inside forest, capped at 300 m; distances to the nearest live fence and dispersed-tree stand are capped at Centre_cap_m.

# Load libraries ----
library(sf)
library(tidyverse)
library(patchwork)
ggplot2::theme_set(cowplot::theme_cowplot())
source("Scripts/spOcc_fns.R")

# Configuration ----
Polys_path <- "Derived/Geospatial/Lc_polys_canopy_meta.gpkg"
## Each land-cover layer before it was cropped to the buffers and snapped, with canopy weights (for the grid)
Uncropped_path <- "Derived/Geospatial/Lc_uncropped_canopy_meta.gpkg"
Ssp_canopy_csv <- "Derived/Excels/Model_inputs/Ssp_canopy_by_survey.csv"
Disc_layer_csv <- "Derived/Excels/Canopy/Disc_composition_by_layer.csv"
Farm_csv <- "Derived/Excels/Canopy/Isolated_trees_by_location.csv"
msOcc_l_path <- "Derived/Rdata/Model_input/Stacked/msOcc_l_meta_97_lc2711.rds"
Lsm_path <- "../Farm_diversity/Derived/Excels/Event_covs_lsm.csv"
Site_covs_path <- "../Ssp-bird-data-wrangling/Derived/Excels/Site_covs.csv"
Pc_locs_path <- "../Ssp-bird-data-wrangling/Derived/Geospatial/shp/Pc_locs_dc.gpkg"
Disc_m <- 50
Buffer_m <- 300
Hex_area_m2 <- pi * Disc_m^2
Hex_width_m <- sqrt(2 * Hex_area_m2 / sqrt(3))
## Grid cells are kept when the digitized land cover covers at least this share of them
Min_digitized_pct <- 95
## Distances from a centre to the nearest live fence or dispersed-tree stand are capped here (m)
Centre_cap_m <- 100
## Farm drawn in the example maps; NULL picks the farm with the most surveyed points among those with all four field habitats
Example_farm <- NULL
## A disc or cell is 'pure' when one class covers at least this share of it
Pure_pct <- 75
## Shares (percent) that describe a disc or cell; pasture is their complement
Comp_cols <- c("Forest_50", "Lf_50", "Dt_area_50", "Dt_cw_50", "Iss_50", "Forbank_50", "Other_50")
## Classifier inputs: shares only, or shares plus proximities from the centre (exp(-distance / Prox_scale_m) to the nearest live fence, dispersed-tree stand and forest edge, the last 1 inside forest)
## Dropped (user, 2026-11-28): dispersed-tree stand area (r = 0.89 with stand canopy, and the two slopes offset each other, which is unstable wherever added stands break that correlation), depth inside forest (above 0 only at forest training points, where forest proximity is already 1) and the other share (no pasture training point holds more than 2% other, so its slopes pushed other ground away from pasture; without it other ground counts like pasture)
Share_features <- c("Forest_50", "Lf_50", "Dt_cw_50")
Centre_features <- c(Share_features, "Prox_lf", "Prox_dt", "Prox_forest")
## Intensive silvopasture counts as dispersed-tree stand at this canopy cover (user, 2026-11-26): in the classifier inputs its area is added to the stand share and this fraction of it to the stand canopy share, and it counts as a stand in the distance to the nearest stand, the plurality label and the flags; the composition tables and figures keep it as its own class. Keep equal to its weight in the silvopasture-canopy script (Canopy_weights)
Iss_canopy_weight <- 0.85
Prox_scale_m <- 25
## Ridge penalty (nnet weight decay) of the penalized multinomial, neighbours in the k-nearest-neighbour classifier, and the classifier that labels the grid; scale and k were chosen on the leave-one-farm-out accuracy (2026-11-24), and the penalty on the leave-one-farm-out log loss of the one-row-per-location training set (2026-11-27: 0.003 best of 0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3 and 1, accuracy 97.6% as at 0.001, against 96.6% at the previous 0.01; retuned 2026-11-28 on the six inputs left after dropping stand area, forest depth and the other share: 0.003 still best, log loss 0.085 against 0.089 at 0.001 and 0.096 at 0.01, accuracy 97.1%), so that accuracy is slightly optimistic
Multinom_decay <- 0.003
Knn_k <- 15
Rf_trees <- 500
Grid_classifier <- "Penalized multinomial, shares + proximity"
Cluster_seed <- 20261124
## Flags for re-checking surveyed points: forest discs under this forest share, pasture discs under this pasture share, live-fence points farther than this from a live fence, dispersed-tree discs under this stand share, and a change of at least this many points in any class between land-cover layers
Flag_forest_pct <- 25
Flag_pasture_pct <- 50
Flag_lf_dist_m <- 30
## Grid cells at least this share 'other' cover go into the Google Earth file as candidates for masking
Mask_other_pct <- 50
Flag_dt_pct <- 25
Flag_change_pct <- 20
Habitat_labels <- c(Pastizales = "Pasture", Live_fence = "Live fence", Dispersed_trees = "Dispersed trees", Bosque = "Forest")
Class_cols <- c(Forest = "#1b5e20", `Dispersed-tree canopy` = "#66bb6a", `Dispersed-tree stand, open` = "#c5e1a5", `Live fence` = "#e69f00", `Intensive silvopasture / forage bank` = "#7b3294", Pasture = "#f0e442", Other = "#9e9e9e")
Label_cols <- c(Pasture = "#f0e442", `Live fence` = "#e69f00", `Dispersed trees` = "#66bb6a", Forest = "#1b5e20")
Habitat_shapes <- c(Pasture = 21, `Live fence` = 24, `Dispersed trees` = 22, Forest = 23, Mosaic = 25)
Fig_dir <- "Figures/Grid_landcover"
Disc_csv <- "Derived/Excels/Grid_landcover/Grid_landcover_disc_composition.csv"
Disc_summary_csv <- "Derived/Excels/Grid_landcover/Grid_landcover_disc_summary.csv"
Classifier_csv <- "Derived/Excels/Grid_landcover/Grid_landcover_classifier_accuracy.csv"
Classifier_rds <- "Derived/Excels/Grid_landcover/Grid_landcover_classifiers.rds"
Cells_csv <- "Derived/Excels/Grid_landcover/Grid_landcover_cells.csv"
## Inputs of the grid intervention scenarios: the cells, the grid's land-cover map, the surveyed points and the feature library (real dispersed-tree stands and live-fence lines) in one GeoPackage, and the fitted grid classifier with the settings its inputs need
Grid_gpkg <- "Derived/Geospatial/Grid_landcover.gpkg"
Grid_inputs_rds <- "Derived/Excels/Grid_landcover/Grid_scenario_inputs.rds"
Coverage_csv <- "Derived/Excels/Grid_landcover/Grid_landcover_coverage.csv"
Flags_csv <- "Derived/Excels/Grid_landcover/Grid_landcover_flags.csv"
Kml_path <- "Derived/Geospatial/kml/Grid_landcover_flags.kml"
## Points left out of the classifiers' training after the user's Google Earth review ('Points checked' in the land-cover edits workbook, 2026-11-26): points with both live fence and dispersed trees ('general ssp'), and G-MB-M-LH_01-B, whose imagery does not match the survey date; the occupancy models keep their collectors' labels. The review's relabels (EPO3_01 dispersed trees, LCA2_10 Mosaic, LD1_05 live fence, LE_06 pasture) are in the wrangling repo's habitat corrections table, so they reach every analysis through the site table
Label_overrides <- tribble(
  ~Id_survey,        ~New_label,
  "G-MB-M-LH_01-B",  "Exclude",
  "G-AD-M-LPA_01",   "Exclude",
  "G-AD-M-LCA2_08",  "Exclude"
)
## Points already reviewed in Google Earth (any survey ID named in 'Points checked') stay in the flags table but leave the Google Earth file, which shows the remaining problems
Review_xlsx <- "Data/Landcover_edits/Attribute_edits.xlsx"
Review_sheet <- "Points checked"
## Reviewed points that go back into the Google Earth file for a second look (user, 2026-11-27): the two 'general ssp' points with both live fence and dispersed trees, real 50 m landscapes the classifier will meet, to decide whether to train on them as live fence or dispersed trees
Rereview_ids <- c("G-AD-M-LPA_01", "G-AD-M-LCA2_08")
## Forage banks entering a surveyed point's 50 m disc, written with those points to their own Google Earth file for review; each description gives the habitats GAICA wrote down for the bird records at the point (2019 survey, column Habitat)
Gaica_xlsx <- "Data/AVES_GAICA_ANALISIS-DISTANCIAMIENTO_2019_V14.xlsx"
Forbank_kmz <- "Derived/Geospatial/kml/Forage_banks_near_points.kmz"
Mosaic_csv <- "Derived/Excels/Grid_landcover/Grid_landcover_mosaic_candidates.csv"
## Google Earth file of the digitized land cover (uncropped layers), one folder per layer and class, filled by class (RGB) at this opacity (0-255)
Lc_kml_path <- "Derived/Geospatial/kml/Digitized_landcover_meta.kml"
Lc_kml_cols <- c(forest = "#1b5e20", setosfor = "#00897b", distrees = "#66bb6a", livefence = "#e69f00", silvopast = "#7b3294", forbanks = "#c2a5cf", intpast = "#f0e442",
                 crops = "#d95f02", shrub = "#a6761d", water = "#1f78b4", devland = "#e31a1c", bareground = "#bdbdbd")
Lc_kml_alpha <- 140
## Live-fence lines as digitized (one file per layer), for review in the land-cover Google Earth file: types F (forest remnant) and untyped shown, S (shrub or foraging row, about 4 m wide) and T (tree, about 10 m wide) available but off; field live-fence points whose nearest digitized fence within Review_fence_m is type S are flagged for re-checking
Linear_files <- c(middle = "linear_middle_final", ubc = "linear_ubc_final", past = "linear_past_final")
Linear_dir <- "../../Mentorship/Digitization_Mathilde/Final_docs/final_shp_for_natalia/current_docs"
Fence_cols <- c(F = "#1b5e20", Untyped = "#ff00ff", S = "#ffd54f", T = "#e69f00")
Review_fence_m <- 30
## Legend of the land-cover Google Earth file (also drawn on screen in Google Earth), with each class code's meaning from the digitization metadata
Lc_legend_png <- "Derived/Geospatial/kml/Digitized_landcover_legend.png"
Lc_legend_csv <- "Derived/Geospatial/kml/Digitized_landcover_legend.csv"
Lc_class_meaning <- c(forest = "Forest: >70% tree cover, >10 years old", setosfor = "Setos forrajeros: forage hedgerows of fodder shrubs and trees ('past' layer only)", distrees = "Dispersed trees: grazing land with >=10% tree cover (trees_perc); isolated-tree crowns too",
                      livefence = "Live fence: linear rows of trees separating paddocks", silvopast = "Intensive silvopasture: forage plants with shrubs and trees at high density", forbanks = "Forage banks", intpast = "Intensive pasture: grazing land with <10% tree cover, and gardens",
                      crops = "Crops", shrub = "Scrub / shrub: naturally scrubby or regenerating land, young plantings", water = "Water", devland = "Developed land: buildings, roads, pavement", bareground = "Bare ground: sandy, eroded or rocky, no vegetation")
Fence_meaning <- c(F = "Live-fence line, type F: forest remnant", Untyped = "Live-fence line, untyped: no type recorded", S = "Live-fence line, type S: shrub or foraging row (about 4 m wide)", T = "Live-fence line, type T: tree (about 10 m wide)")
## A Mosaic point is a candidate for a habitat when the grid classifier gives it at least this probability and the other classifiers agree
Mosaic_min_p <- 0.8
dir.create(Fig_dir, showWarnings = FALSE)
dir.create(dirname(Kml_path), showWarnings = FALSE)

# Functions ----
## Long table of a composition table's classes, for stacked bars; dispersed-tree stands split into canopy and open stand
composition_long <- function(comp) {
  comp |>
    mutate(Forest = Forest_50, `Dispersed-tree canopy` = Dt_cw_50, `Dispersed-tree stand, open` = Dt_area_50 - Dt_cw_50, `Live fence` = Lf_50,
           `Intensive silvopasture / forage bank` = Iss_50 + Forbank_50, Pasture = Pasture_50, Other = Other_50) |>
    pivot_longer(all_of(names(Class_cols)), names_to = "Class", values_to = "Pct") |>
    mutate(Class = factor(Class, levels = rev(names(Class_cols))))
}

## Shares (percent) of each class within the given areas (one row per area id) from polygons already cut to those areas, with their area in M2
summarise_shares <- function(pieces, by) {
  pieces |>
    summarise(Digitized_pct = 100 * sum(M2) / Hex_area_m2,
              Forest_50 = 100 * sum(M2 * (lc_typ2 == "forest")) / sum(M2), Pasture_50 = 100 * sum(M2 * (lc_typ2 == "intpast")) / sum(M2), Other_50 = 100 * sum(M2 * (lc_typ2 == "other")) / sum(M2),
              Lf_50 = 100 * sum(M2 * (lc_typ == "livefence")) / sum(M2), Iss_50 = 100 * sum(M2 * (lc_typ == "silvopast")) / sum(M2), Forbank_50 = 100 * sum(M2 * (lc_typ == "forbanks")) / sum(M2),
              Dt_area_50 = 100 * sum(M2 * (lc_typ == "distrees")) / sum(M2), Dt_cw_50 = 100 * sum(M2 * (lc_typ == "distrees") * Canopy_weight) / sum(M2), .by = all_of(by))
}

## Distances from centre points to the nearest live fence and dispersed-tree stand or intensive silvopasture (capped at Centre_cap_m) and the signed distance to the forest edge (negative inside forest, capped at Buffer_m), within one set of polygons
centre_distances <- function(centres, polys) {
  dist_to <- function(target, cap) if (nrow(target) == 0) rep(cap, nrow(centres)) else pmin(as.numeric(st_distance(centres, st_union(target))), cap)
  forest <- filter(polys, lc_typ2 == "forest")
  open <- filter(polys, lc_typ2 != "forest")
  in_forest <- if (nrow(forest) == 0) rep(FALSE, nrow(centres)) else lengths(st_intersects(centres, st_union(forest))) > 0
  tibble(Dist_lf = dist_to(filter(polys, lc_typ == "livefence"), Centre_cap_m), Dist_dt = dist_to(filter(polys, lc_typ %in% c("distrees", "silvopast")), Centre_cap_m),
         Dist_forest = if_else(in_forest, -dist_to(open, Buffer_m), dist_to(forest, Buffer_m)))
}

## Plurality label: the habitat whose class covers most of the disc (dispersed-tree stands by area, intensive silvopasture and forage banks counted with dispersed trees, other with pasture)
plurality_label <- function(comp) {
  shares <- with(comp, cbind(Pastizales = Pasture_50 + Other_50, Live_fence = Lf_50, Dispersed_trees = Dt_area_50 + Iss_50 + Forbank_50, Bosque = Forest_50))
  factor(colnames(shares)[max.col(shares, ties.method = "first")], levels = names(Habitat_labels))
}

## Classifier inputs on a common 0-1 scale: shares as proportions (intensive silvopasture folded into the dispersed-tree stand shares), centre distances as proximities
feature_matrix <- \(data, features) classifier_inputs(data, features, Iss_canopy_weight, Prox_scale_m)

## Each classifier takes training data (with Habitat_split) and new data and returns a matrix of class probabilities (rows = new data, columns = habitats)
Classifiers <- list(
  `Multinomial, shares` = \(train, new) predict(nnet::multinom(Habitat_split ~ ., data = data.frame(feature_matrix(train, Share_features), Habitat_split = train$Habitat_split), trace = FALSE, maxit = 1000), newdata = data.frame(feature_matrix(new, Share_features)), type = "probs"),
  `Penalized multinomial, shares + proximity` = \(train, new) predict(nnet::multinom(Habitat_split ~ ., data = data.frame(feature_matrix(train, Centre_features), Habitat_split = train$Habitat_split), trace = FALSE, maxit = 1000, decay = Multinom_decay), newdata = data.frame(feature_matrix(new, Centre_features)), type = "probs"),
  `k-nearest neighbours, shares + proximity` = \(train, new) {
    x_train <- feature_matrix(train, Centre_features)
    x_new <- feature_matrix(new, Centre_features)
    nearest <- apply(x_new, 1, \(x) order(colSums((t(x_train) - x)^2))[seq_len(Knn_k)])
    t(apply(matrix(nearest, nrow = Knn_k), 2, \(i) table(factor(train$Habitat_split[i], levels = names(Habitat_labels))) / Knn_k))
  },
  `Classification tree, shares + proximity` = \(train, new) predict(rpart::rpart(Habitat_split ~ ., data = data.frame(feature_matrix(train, Centre_features), Habitat_split = train$Habitat_split), method = "class"), newdata = data.frame(feature_matrix(new, Centre_features)), type = "prob")
)
## Random forest (probability forest of Rf_trees trees), when the ranger package is installed
if (requireNamespace("ranger", quietly = TRUE)) {
  Classifiers$`Random forest, shares + proximity` <- \(train, new) predict(ranger::ranger(Habitat_split ~ ., data = data.frame(feature_matrix(train, Centre_features), Habitat_split = train$Habitat_split), num.trees = Rf_trees, probability = TRUE, seed = Cluster_seed), data = data.frame(feature_matrix(new, Centre_features)))$predictions
}

## Leave-one-farm-out class probabilities from one classifier, so a farm's own points never train its predictions
lofo_probs <- function(classifier, data) {
  probs <- matrix(NA_real_, nrow(data), length(Habitat_labels), dimnames = list(NULL, names(Habitat_labels)))
  for (f in unique(data$Farm)) {
    held <- data$Farm == f
    probs[held, ] <- classifier(data[!held, ], data[held, ])[, names(Habitat_labels), drop = FALSE]
  }
  probs
}
prob_label <- \(probs) factor(colnames(probs)[max.col(probs, ties.method = "first")], levels = colnames(probs))

## Google Earth file with one folder per farm: flagged points (pins coloured by field habitat, with their 50 m discs) and grid cells to mask (grey hexagons), each with a description of why it is included; extra_folders: optional named list of single-part polygons (with Name and Description), each list element a folder of its own, placed first in the order given
write_flag_kml <- function(points, cells, path, disc_m, extra_folders = list(), doc_name = "Grid land cover: points to re-check and cells to mask") {
  pin_cols <- c(Pastizales = "ff42e4f0", Live_fence = "ff009fe6", Dispersed_trees = "ff6abb66", Bosque = "ff205e1b", Mosaic = "ffff00ff")
  esc <- \(x) gsub("&", "&amp;", gsub("<", "&lt;", x))
  ring_text <- \(xy) paste(sprintf("%.7f,%.7f", xy[, 1], xy[, 2]), collapse = " ")
  styles <- c(map_chr(names(pin_cols), \(h) sprintf('<Style id="%s"><IconStyle><color>%s</color><scale>0.9</scale><Icon><href>http://maps.google.com/mapfiles/kml/paddle/wht-blank.png</href></Icon></IconStyle><LineStyle><color>%s</color><width>2</width></LineStyle><PolyStyle><fill>0</fill></PolyStyle></Style>', h, pin_cols[[h]], pin_cols[[h]])),
              '<Style id="Mask"><LineStyle><color>ff505050</color><width>1</width></LineStyle><PolyStyle><color>66808080</color></PolyStyle></Style>')
  ll <- st_coordinates(st_transform(points, 4326))
  discs <- st_buffer(points, disc_m) |> st_transform(4326) |> st_coordinates()
  point_marks <- tibble(Farm = points$Farm, Type = "point", Mark = map_chr(seq_len(nrow(points)), \(i) sprintf('<Placemark><name>%s</name><description><![CDATA[%s]]></description><styleUrl>#%s</styleUrl><MultiGeometry><Point><coordinates>%.7f,%.7f</coordinates></Point><Polygon><outerBoundaryIs><LinearRing><coordinates>%s</coordinates></LinearRing></outerBoundaryIs></Polygon></MultiGeometry></Placemark>',
                                                                                         esc(points$Id_survey[i]), points$Description[i], points$Habitat_split[i], ll[i, 1], ll[i, 2], ring_text(discs[discs[, "L2"] == i, c("X", "Y")]))))
  hexes <- st_coordinates(st_transform(cells, 4326))
  cell_marks <- tibble(Farm = cells$Farm, Type = "cell", Mark = map_chr(seq_len(nrow(cells)), \(i) sprintf('<Placemark><name>Cell %s</name><description><![CDATA[%s]]></description><styleUrl>#Mask</styleUrl><Polygon><outerBoundaryIs><LinearRing><coordinates>%s</coordinates></LinearRing></outerBoundaryIs></Polygon></Placemark>',
                                                                                       cells$Cell[i], cells$Description[i], ring_text(hexes[hexes[, "L2"] == i, c("X", "Y")]))))
  folders <- bind_rows(point_marks, cell_marks) |>
    summarise(Folder = sprintf("<Folder><name>%s (%d points, %d cells)</name><open>0</open>%s</Folder>", esc(first(Farm)), sum(Type == "point"), sum(Type == "cell"), paste(Mark, collapse = "")), .by = Farm) |>
    arrange(Farm)
  if (length(extra_folders)) styles <- c(styles, '<Style id="Extra"><LineStyle><color>ff94327b</color><width>3</width></LineStyle><PolyStyle><color>6694327b</color></PolyStyle></Style>')
  extra <- imap_chr(extra_folders, \(x, name) {
    rings <- st_coordinates(st_transform(x, 4326))
    sprintf("<Folder><name>%s (%d)</name><open>0</open>%s</Folder>", esc(name), nrow(x), paste(map_chr(seq_len(nrow(x)), \(i) sprintf('<Placemark><name>%s</name><description><![CDATA[%s]]></description><styleUrl>#Extra</styleUrl><Polygon><outerBoundaryIs><LinearRing><coordinates>%s</coordinates></LinearRing></outerBoundaryIs></Polygon></Placemark>',
                                                                                                         esc(x$Name[i]), x$Description[i], ring_text(rings[rings[, "L2"] == i & rings[, "L1"] == 1, c("X", "Y")]))), collapse = ""))
  })
  writeLines(c('<?xml version="1.0" encoding="UTF-8"?>', paste0('<kml xmlns="http://www.opengis.net/kml/2.2"><Document><name>', esc(doc_name), '</name>'), styles, unname(extra), folders$Folder, "</Document></kml>"), path)
}

## Google Earth file of land-cover polygons: an optional legend image pinned to the screen (legend_href, relative to the file), optional live-fence lines by type (one placemark per line, the types in fence_on shown on opening), then one folder per layer (only the first in layer_order shown on opening) with a subfolder per class, polygons filled by class; each polygon's description gives what it is, its class, layer, source feature id (lc_id in the digitized layers, for edits), imagery date, data year, tree cover and canopy weight; imagery dates before 2000 are placeholders and shown as unknown
write_landcover_kml <- function(polys, path, class_cols, alpha, layer_order, fence_lines = NULL, fence_cols = NULL, fence_on = names(fence_cols), legend_href = NULL) {
  kml_col <- \(hex, a) sprintf("%02x%s%s%s", a, substr(hex, 6, 7), substr(hex, 4, 5), substr(hex, 2, 3))
  styles <- map_chr(names(class_cols), \(cl) sprintf('<Style id="%s"><LineStyle><color>%s</color><width>1</width></LineStyle><PolyStyle><color>%s</color></PolyStyle></Style>', cl, kml_col(class_cols[[cl]], 255), kml_col(class_cols[[cl]], alpha)))
  ring_text <- \(xy) paste(sprintf("%.7f,%.7f", xy[, 1], xy[, 2]), collapse = " ")
  polygon_text <- \(rings) paste0("<Polygon><outerBoundaryIs><LinearRing><coordinates>", ring_text(rings[[1]]), "</coordinates></LinearRing></outerBoundaryIs>",
                                  paste0("<innerBoundaryIs><LinearRing><coordinates>", map_chr(rings[-1], ring_text), "</coordinates></LinearRing></innerBoundaryIs>", collapse = ""), "</Polygon>")
  polys <- polys |> st_collection_extract("POLYGON") |> st_transform(4326) |> filter(lc_typ %in% names(class_cols))
  geoms <- map_chr(st_geometry(polys), \(g) paste0("<MultiGeometry>", paste(map_chr(st_cast(st_sfc(g), "POLYGON"), polygon_text), collapse = ""), "</MultiGeometry>"))
  marks <- polys |>
    st_drop_geometry() |>
    mutate(Source = case_when(str_starts(lc_id, "T") ~ "Isolated-tree crown (from the individual-tree points)", !is.na(lc_id) ~ "Digitized polygon", lc_typ == "livefence" ~ "Live fences digitized as lines (all of this layer's, buffered)", .default = "No source feature id"),
           Mark = sprintf('<Placemark><name>%s</name><description><![CDATA[<b>lc_id:</b> %s<br><b>%s</b><br><b>Class:</b> %s (%s)<br><b>Layer:</b> %s<br><b>Imagery date:</b> %s<br><b>Data year:</b> %s<br><b>Tree cover (trees_perc):</b> %s<br><b>Canopy weight:</b> %.2f]]></description><styleUrl>#%s</styleUrl>%s</Placemark>',
                          if_else(is.na(lc_id), lc_typ, paste(lc_id, lc_typ)), coalesce(lc_id, "none"), Source, lc_typ, lc_typ2, Lc_period, if_else(image_date >= as.Date("2000-01-01"), format(image_date), "unknown", missing = "unknown"),
                          coalesce(data_year, "unknown"), if_else(is.na(trees_perc), "-", paste0(trees_perc, "%")), Canopy_weight, lc_typ, geoms))
  class_folders <- marks |>
    summarise(Folder = sprintf("<Folder><name>%s (%d)</name>%s</Folder>", first(lc_typ), n(), paste(Mark, collapse = "")), .by = c(Lc_period, lc_typ)) |>
    arrange(match(lc_typ, names(class_cols)))
  layer_folders <- class_folders |>
    summarise(Folder = paste(Folder, collapse = ""), .by = Lc_period) |>
    arrange(match(Lc_period, layer_order)) |>
    mutate(Folder = sprintf("<Folder><name>Layer: %s</name><visibility>%d</visibility><open>0</open>%s</Folder>", Lc_period, as.integer(Lc_period == layer_order[1]), Folder))
  review <- character()
  if (!is.null(fence_lines)) {
    styles <- c(styles, map_chr(names(fence_cols), \(ty) sprintf('<Style id="Fence_%s"><LineStyle><color>%s</color><width>4</width></LineStyle></Style>', ty, kml_col(fence_cols[[ty]], 255))))
    fence_lines <- st_transform(fence_lines, 4326)
    line_xy <- st_coordinates(fence_lines)
    fence_marks <- fence_lines |>
      st_drop_geometry() |>
      mutate(Row = row_number(), Mark = sprintf('<Placemark><name>%s</name><description><![CDATA[<b>lc_id:</b> %s<br><b>Live-fence type (tree_shrub):</b> %s<br><b>Layer:</b> %s<br><b>Length:</b> %.0f m]]></description><styleUrl>#Fence_%s</styleUrl><LineString><tessellate>1</tessellate><coordinates>%s</coordinates></LineString></Placemark>',
                                             lc_id, lc_id, Type, Lc_period, Length_m, Type, map_chr(Row, \(i) ring_text(line_xy[line_xy[, "L1"] == i, c("X", "Y"), drop = FALSE]))))
    review <- fence_marks |>
      summarise(Folder = paste(Mark, collapse = ""), N = n(), .by = c(Type, Lc_period)) |>
      summarise(Folder = sprintf("<Folder><name>Live-fence lines: type %s (%d)</name><visibility>%d</visibility><open>0</open>%s</Folder>", first(Type), sum(N), as.integer(first(Type) %in% fence_on),
                                 paste(sprintf("<Folder><name>%s (%d)</name>%s</Folder>", Lc_period, N, Folder), collapse = "")), .by = Type) |>
      arrange(match(Type, names(fence_cols))) |>
      pull(Folder)
  }
  if (!is.null(legend_href)) review <- c('<ScreenOverlay><name>Legend</name><Icon><href>' |> paste0(legend_href, '</href></Icon><overlayXY x="0" y="1" xunits="fraction" yunits="fraction"/><screenXY x="0.01" y="0.98" xunits="fraction" yunits="fraction"/><size x="0" y="0" xunits="pixels" yunits="pixels"/></ScreenOverlay>'), review)
  writeLines(c('<?xml version="1.0" encoding="UTF-8"?>', '<kml xmlns="http://www.opengis.net/kml/2.2"><Document><name>Digitized land cover</name>', styles, review, layer_folders$Folder, "</Document></kml>"), path)
}

# Disc composition of the surveyed points ----
## One row per modelled location and year-group (the seasons of a year-group share a land-cover layer), plus the Mosaic points the models leave out
Farms <- read_csv(Farm_csv, show_col_types = FALSE) |> mutate(Farm = str_remove(Id_group, "^[A-Z]+-")) |> select(Id_survey, Farm)
Ssp_canopy <- read_csv(Ssp_canopy_csv, col_types = cols(Id_survey = "c", Year_grp = "c"))
Modelled <- readRDS(msOcc_l_path)$occ.covs |>
  mutate(across(c(Id_survey, Year_grp, Habitat), as.character)) |>
  distinct(Id_survey, Year_grp, Habitat) |>
  mutate(Habitat_split = as.character(split_ssp(Habitat, Id_survey, Lsm_path, Site_covs_path)))
Site_habitat <- distinct(read_csv(Lsm_path, show_col_types = FALSE), Id_survey = as.character(Id_survey), Id_survey_no_dc) |>
  left_join(distinct(read_csv(Site_covs_path, show_col_types = FALSE), Id_survey_no_dc, Site_habitat = Habitat), by = "Id_survey_no_dc", relationship = "many-to-one")
Mosaic_rows <- Ssp_canopy |>
  left_join(Site_habitat, by = "Id_survey", relationship = "many-to-one") |>
  filter(Site_habitat == "Mosaic") |>
  mutate(Habitat_split = "Mosaic") |>
  select(Id_survey, Year_grp, Habitat_split)
Disc <- bind_rows(select(Modelled, Id_survey, Year_grp, Habitat_split), Mosaic_rows) |>
  mutate(Habitat_split = factor(Habitat_split, levels = c(names(Habitat_labels), "Mosaic"))) |>
  left_join(Ssp_canopy, by = c("Id_survey", "Year_grp"), relationship = "one-to-one") |>
  left_join(Farms, by = "Id_survey", relationship = "many-to-one") |>
  left_join(Label_overrides, by = "Id_survey", relationship = "many-to-one") |>
  mutate(Habitat_split = factor(if_else(!is.na(New_label) & New_label != "Exclude", New_label, as.character(Habitat_split)), levels = levels(Habitat_split)), Exclude = coalesce(New_label == "Exclude", FALSE)) |>
  select(-New_label)
stopifnot(!anyNA(select(Disc, Habitat_split, Lc_layer, Farm, all_of(Comp_cols))), all(Label_overrides$Id_survey %in% Disc$Id_survey))

## Centre distances, from each row's buffer polygons in its matched layer; rows whose values the canopy script gap-filled from the same location digitized under another institution's survey ID take that ID's polygons
Polys <- st_read(Polys_path, quiet = TRUE) |> st_make_valid()
Pc_locs <- st_read(Pc_locs_path, quiet = TRUE) |>
  filter(Department == "Meta") |>
  st_transform(st_crs(Polys)) |>
  select(Id_survey) |>
  left_join(Farms, by = "Id_survey", relationship = "one-to-one")
Point_layers <- distinct(Disc, Id_survey, Lc_layer)
Point_dist <- map(seq_len(nrow(Point_layers)), \(i) {
  key <- Point_layers[i, ]
  same_location <- Site_habitat$Id_survey[Site_habitat$Id_survey_no_dc == Site_habitat$Id_survey_no_dc[Site_habitat$Id_survey == key$Id_survey]]
  candidates <- filter(Polys, Id_survey %in% c(key$Id_survey, same_location), Lc_period == key$Lc_layer)
  source_id <- if (key$Id_survey %in% candidates$Id_survey) key$Id_survey else sort(unique(candidates$Id_survey))[1]
  centre_distances(filter(Pc_locs, Id_survey == key$Id_survey), filter(candidates, Id_survey == source_id)) |> bind_cols(key)
}) |>
  list_rbind()
Disc <- Disc |>
  left_join(Point_dist, by = c("Id_survey", "Lc_layer"), relationship = "many-to-one") |>
  select(Id_survey, Year_grp, Lc_layer, Farm, Habitat_split, Exclude, Pasture_50, all_of(Comp_cols), Dist_lf, Dist_dt, Dist_forest) |>
  arrange(Habitat_split, Id_survey, Year_grp)
stopifnot(!anyNA(Disc))
write_csv(Label_overrides, "Derived/Excels/Grid_landcover/Grid_landcover_label_overrides.csv")
## Training set: one row per physical location, so the classifiers are trained and their accuracy reported on independent points (a location's rows, under several survey IDs or year-groups, share the field habitat and differ little in the disc: identical at the median location, 2026-11-27); the kept row is from the layer the grid uses there (ubc, else middle, else past), latest year-group
Train <- filter(Disc, Habitat_split != "Mosaic", !Exclude) |>
  left_join(distinct(Site_habitat, Id_survey, Id_survey_no_dc), by = "Id_survey", relationship = "many-to-one") |>
  arrange(Id_survey_no_dc, match(Lc_layer, c("ubc", "middle", "past")), desc(Year_grp)) |>
  distinct(Id_survey_no_dc, .keep_all = TRUE) |>
  select(-Id_survey_no_dc) |>
  mutate(Habitat_split = droplevels(Habitat_split))
cat("Training points:", nrow(Train), "locations (from", sum(Disc$Habitat_split != "Mosaic" & !Disc$Exclude), "location by year-group rows)\n")
## Every row with In_training marking the training rows, for the report
write_csv(mutate(Disc, In_training = paste(Id_survey, Year_grp) %in% paste(Train$Id_survey, Train$Year_grp), across(c(Dist_lf, Dist_dt, Dist_forest), \(x) round(x, 1))), Disc_csv)

Disc_summary <- Disc |>
  mutate(Ssp_other = Iss_50 + Forbank_50) |>
  pivot_longer(c(Forest_50, Pasture_50, Lf_50, Dt_area_50, Dt_cw_50, Ssp_other, Other_50, Dist_lf, Dist_dt, Dist_forest), names_to = "Class", values_to = "Value") |>
  summarise(N = n(), Median = median(Value), Q25 = quantile(Value, 0.25), Q75 = quantile(Value, 0.75), Mean = mean(Value), .by = c(Habitat_split, Class)) |>
  mutate(across(Median:Mean, \(x) round(x, 1))) |>
  arrange(Habitat_split, Class)
write_csv(Disc_summary, Disc_summary_csv)

## Stacked bar per disc, sorted within habitat by the habitat's own class
Disc_order <- Disc |>
  mutate(Own = case_when(Habitat_split == "Bosque" ~ Forest_50, Habitat_split == "Pastizales" ~ Pasture_50, Habitat_split == "Live_fence" ~ Lf_50, Habitat_split == "Dispersed_trees" ~ Dt_area_50, .default = Forest_50)) |>
  arrange(Habitat_split, desc(Own)) |>
  mutate(Rank = row_number(), .by = Habitat_split)
Disc_bars <- composition_long(Disc_order) |>
  mutate(Habitat = factor(c(Habitat_labels, Mosaic = "Mosaic")[as.character(Habitat_split)], levels = c(Habitat_labels, "Mosaic"))) |>
  ggplot(aes(Rank, Pct, fill = Class)) +
  geom_col(width = 1) +
  facet_grid(~ Habitat, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = Class_cols, breaks = names(Class_cols)) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = "Surveyed point and year-group (sorted by its own habitat's share)", y = "Share of the 50 m disc (%)", fill = NULL) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom", strip.background = element_blank(), strip.clip = "off", legend.text = element_text(size = 10)) +
  guides(fill = guide_legend(nrow = 3))
ggsave(file.path(Fig_dir, "Disc_composition_by_habitat.png"), Disc_bars, width = 10, height = 5, dpi = 300, bg = "white")
print(Disc_bars)

# Recovering the field habitat from the disc ----
Lofo <- map(Classifiers, \(cl) lofo_probs(cl, Train))
Lofo$`Plurality rule` <- model.matrix(~ 0 + plurality_label(Train))
colnames(Lofo$`Plurality rule`) <- names(Habitat_labels)
Classifier_accuracy <- imap(Lofo, \(p, name) {
  pred <- prob_label(p)
  truth <- Train$Habitat_split
  p_true <- p[cbind(seq_len(nrow(p)), match(truth, colnames(p)))]
  bind_rows(tibble(Habitat_split = as.character(truth), Correct = pred == truth, Merged_correct = fct_collapse(pred, Ssp = c("Live_fence", "Dispersed_trees")) == fct_collapse(truth, Ssp = c("Live_fence", "Dispersed_trees")), P_true = p_true)) |>
    summarise(Accuracy = 100 * mean(Correct), Merged_accuracy = 100 * mean(Merged_correct), Mean_p_true = mean(P_true), .by = Habitat_split) |>
    bind_rows(tibble(Habitat_split = "All", Accuracy = 100 * mean(pred == truth), Merged_accuracy = 100 * mean(fct_collapse(pred, Ssp = c("Live_fence", "Dispersed_trees")) == fct_collapse(truth, Ssp = c("Live_fence", "Dispersed_trees"))), Mean_p_true = mean(p_true))) |>
    mutate(Classifier = name)
}) |>
  list_rbind() |>
  mutate(across(c(Accuracy, Merged_accuracy), \(x) round(x, 1)), Mean_p_true = round(Mean_p_true, 3)) |>
  select(Classifier, Habitat_split, Accuracy, Merged_accuracy, Mean_p_true)
write_csv(Classifier_accuracy, Classifier_csv)
print(filter(Classifier_accuracy, Habitat_split == "All"))

## The grid classifier refitted on all surveyed points, its coefficients, and its probabilities for the Mosaic points
Final_multinom <- nnet::multinom(Habitat_split ~ ., data = data.frame(feature_matrix(Train, Centre_features), Habitat_split = Train$Habitat_split), trace = FALSE, maxit = 1000, decay = Multinom_decay)
Final_tree <- rpart::rpart(Habitat_split ~ ., data = data.frame(feature_matrix(Train, Centre_features), Habitat_split = Train$Habitat_split), method = "class")
Mosaic_probs <- Classifiers[[Grid_classifier]](Train, filter(Disc, Habitat_split == "Mosaic"))
## Mosaic points as candidates for one of the four habitats: the grid classifier's probabilities, with the labels of the tree (and random forest, when installed) as a second opinion; a candidate when the classifier gives one habitat at least Mosaic_min_p and every other classifier agrees
Mosaic_second <- map(Classifiers[intersect(c("Classification tree, shares + proximity", "Random forest, shares + proximity"), names(Classifiers))], \(cl) as.character(prob_label(cl(Train, filter(Disc, Habitat_split == "Mosaic"))[, names(Habitat_labels)])))
Mosaic_candidates <- filter(Disc, Habitat_split == "Mosaic") |>
  select(Id_survey, Year_grp, Farm, Forest_50, Pasture_50, Lf_50, Dt_area_50, Dt_cw_50, Other_50, Dist_lf, Dist_dt, Dist_forest) |>
  bind_cols(as_tibble(round(Mosaic_probs[, names(Habitat_labels)], 2))) |>
  mutate(Label = as.character(prob_label(Mosaic_probs[, names(Habitat_labels)])), P_label = round(apply(Mosaic_probs, 1, max), 2), Tree = Mosaic_second[[1]], Forest_rf = if (length(Mosaic_second) > 1) Mosaic_second[[2]] else NA_character_,
         Candidate = P_label >= Mosaic_min_p & Label == Tree & (is.na(Forest_rf) | Label == Forest_rf), across(c(Forest_50:Dist_forest), \(x) round(x, 1))) |>
  arrange(desc(Candidate), desc(P_label))
write_csv(Mosaic_candidates, Mosaic_csv)
print(select(Mosaic_candidates, Id_survey, Label, P_label, Tree, Forest_rf, Candidate))
## Unsupervised check: Gaussian mixture clusters of the same inputs, compared with field habitat
## Mclust() calls mclustBIC() unqualified, so it must be visible from here
mclustBIC <- mclust::mclustBIC
set.seed(Cluster_seed)
Clusters <- mclust::Mclust(feature_matrix(Train, Centre_features), G = 4:8, verbose = FALSE)
Cluster_table <- table(Field = Train$Habitat_split, Cluster = Clusters$classification)
saveRDS(list(Confusion = map(Lofo, \(p) table(Field = Train$Habitat_split, Predicted = prob_label(p))), Coefficients = coef(Final_multinom), Tree = Final_tree,
             Mosaic = bind_cols(select(filter(Disc, Habitat_split == "Mosaic"), Id_survey, Year_grp, Forest_50, Pasture_50, Lf_50, Dt_area_50), as_tibble(round(Mosaic_probs, 2))),
             Cluster_table = Cluster_table, Cluster_ari = mclust::adjustedRandIndex(Train$Habitat_split, Clusters$classification), Cluster_g = Clusters$G), Classifier_rds)

# Points to re-check ----
## Land cover that changed between layers at the same point
Layer_change <- read_csv(Disc_layer_csv, show_col_types = FALSE) |>
  filter(Id_survey %in% Disc$Id_survey) |>
  pivot_longer(c(Forest_50, Pasture_50, Other_50, Lf_50, Dt_area_50), names_to = "Class", values_to = "Pct") |>
  summarise(Range = max(Pct) - min(Pct), Layers = paste(sort(unique(Lc_layer)), collapse = "/"), .by = c(Id_survey, Class)) |>
  filter(str_detect(Layers, "/")) |>
  slice_max(Range, by = Id_survey, with_ties = FALSE)
## Live-fence lines within the Meta 300 m buffers, with their digitized type (two lines spell it out as 'shrub' / 'tree')
Fence_lines <- imap(Linear_files, \(f, p) st_read(file.path(Linear_dir, f), quiet = TRUE) |> mutate(Lc_period = p)) |>
  bind_rows() |>
  st_transform(st_crs(Polys)) |>
  st_filter(st_union(st_buffer(Pc_locs, Buffer_m))) |>
  mutate(Type = coalesce(case_match(tree_shrub, c("S", "shrub") ~ "S", c("T", "tree") ~ "T", "F" ~ "F"), "Untyped"), Length_m = as.numeric(st_length(geometry))) |>
  select(lc_id, Lc_period, Type, Length_m)
print(summarise(st_drop_geometry(Fence_lines), Km = round(sum(Length_m) / 1000, 1), .by = c(Lc_period, Type)))
## Field live-fence points (per survey ID and matched layer) whose nearest digitized fence in that layer is type S and within Review_fence_m
Lf_points <- Pc_locs |>
  select(Id_survey) |>
  inner_join(distinct(filter(Disc, Habitat_split == "Live_fence"), Id_survey, Lc_layer), by = "Id_survey", relationship = "one-to-many")
S_fence <- map(unique(Lf_points$Lc_layer), \(p) {
  pts <- filter(Lf_points, Lc_layer == p)
  lines <- filter(Fence_lines, Lc_period == p)
  nearest <- st_nearest_feature(pts, lines)
  st_drop_geometry(pts) |> mutate(Fence_id = lines$lc_id[nearest], Fence_type = lines$Type[nearest], Fence_dist = as.numeric(st_distance(pts, lines[nearest, ], by_element = TRUE)))
}) |>
  bind_rows() |>
  filter(Fence_type == "S", Fence_dist <= Review_fence_m) |>
  mutate(S_fence = sprintf("%s, %.0f m away", Fence_id, Fence_dist)) |>
  select(Id_survey, Lc_layer, S_fence)
cat("Field live-fence points next to a shrub (S) fence:", nrow(S_fence), "\n")
Lofo_pred <- prob_label(Lofo[[Grid_classifier]])
Flags <- Train |>
  mutate(Predicted = Lofo_pred, P_pred = apply(Lofo[[Grid_classifier]], 1, max)) |>
  bind_rows(filter(Disc, Habitat_split == "Mosaic") |> mutate(Predicted = prob_label(Mosaic_probs), P_pred = apply(Mosaic_probs, 1, max))) |>
  left_join(Layer_change, by = "Id_survey", relationship = "many-to-one") |>
  left_join(S_fence, by = c("Id_survey", "Lc_layer"), relationship = "many-to-one") |>
  mutate(Reason = pmap_chr(list(Habitat_split, Forest_50, Pasture_50, Lf_50, Dist_lf, Dt_area_50 + Iss_50, Predicted, Range, Class, Layers, S_fence), \(h, f, p, l, dl, d, pr, r, cl, ly, sf) paste(c(
    if (h == "Bosque" && f < Flag_forest_pct) sprintf("forest point, %.0f%% forest in disc", f),
    if (h == "Pastizales" && p < Flag_pasture_pct) sprintf("pasture point, %.0f%% pasture in disc", p),
    if (h == "Live_fence" && dl > Flag_lf_dist_m) sprintf("live-fence point %.0f m from nearest live fence (%.0f%% of disc)", dl, l),
    if (!is.na(sf)) sprintf("live-fence point whose nearest digitized fence is shrub type S (%s), possibly a young fence", sf),
    if (h == "Dispersed_trees" && d < Flag_dt_pct) sprintf("dispersed-tree point, %.0f%% stand or intensive silvopasture in disc", d),
    if (h != "Mosaic" && pr != h) sprintf("classified as %s (held-out farm)", Habitat_labels[[as.character(pr)]]),
    if (h == "Mosaic") sprintf("Mosaic point (not modelled), classified as %s", Habitat_labels[[as.character(pr)]]),
    if (!is.na(r) && r >= Flag_change_pct) sprintf("%s changes by %.0f points between layers %s", str_remove(cl, "_50"), r, ly)), collapse = "; "))) |>
  filter(Reason != "") |>
  summarise(Habitat_split = first(Habitat_split), Farm = first(Farm), Year_grps = paste(Year_grp, collapse = ", "), Layers_used = paste(unique(Lc_layer), collapse = ", "), Reason = paste(unique(unlist(str_split(Reason, "; "))), collapse = "; "),
            across(c(Forest_50, Pasture_50, Lf_50, Dt_area_50, Dt_cw_50, Iss_50, Other_50, Dist_lf, Dist_dt, Dist_forest), \(x) round(first(x), 1)), Predicted = first(Predicted), P_pred = round(first(P_pred), 2), .by = Id_survey) |>
  arrange(Habitat_split, Id_survey)
write_csv(Flags, Flags_csv)
cat("Points flagged for re-checking:", nrow(Flags), "\n")
Flag_points <- Pc_locs |>
  select(-Farm) |>
  inner_join(Flags, by = "Id_survey", relationship = "one-to-one") |>
  mutate(Description = sprintf("<b>Field habitat:</b> %s<br><b>Why flagged:</b> %s<br><b>Year-groups:</b> %s (layer %s)<br><b>50 m disc:</b> forest %.0f%%, pasture %.0f%%, live fence %.0f%%, dispersed-tree stand %.0f%% (canopy %.0f%%), intensive silvopasture %.0f%%, other %.0f%%<br><b>From the centre:</b> live fence %.0f m, dispersed trees or intensive silvopasture %.0f m, forest edge %.0f m<br><b>Classifier:</b> %s (p = %.2f)",
                               c(Habitat_labels, Mosaic = "Mosaic")[as.character(Habitat_split)], Reason, Year_grps, Layers_used, Forest_50, Pasture_50, Lf_50, Dt_area_50, Dt_cw_50, Iss_50, Other_50, Dist_lf, Dist_dt, Dist_forest, Habitat_labels[as.character(Predicted)], P_pred))

# Hexagonal grid ----
## One land-cover map for the grid: the uncropped 'ubc' layer where it exists, the uncropped 'middle' layer elsewhere (the latest digitization of each location)
Uncropped <- st_read(Uncropped_path, quiet = TRUE) |> st_make_valid()
Ubc_extent <- Uncropped |> filter(Lc_period == "ubc") |> st_union()
## A few polygons overlap within a layer, almost all duplicated polygons of one class (e.g. forest in 'ubc'), so polygons of the same class and canopy weight are dissolved and that ground is counted once; overlaps between classes are a few square metres and are left
Grid_lc <- bind_rows(filter(Uncropped, Lc_period == "ubc"), filter(Uncropped, Lc_period == "middle") |> st_difference(Ubc_extent)) |>
  group_by(Lc_period, lc_typ, lc_typ2, Crown, Canopy_weight) |>
  summarise(geom = st_union(geom), .groups = "drop")
## Back to single polygons, so intersections with the cells stay fast
Grid_lc <- Grid_lc[st_dimension(Grid_lc) == 2, ] |>
  st_collection_extract("POLYGON") |>
  st_cast("POLYGON")
## One point per location, and cells over their 300 m buffers
Pc_unique <- Pc_locs |> filter(!duplicated(round(st_coordinates(geom))))
Hexes <- st_make_grid(st_union(st_buffer(Pc_unique, Buffer_m)), cellsize = Hex_width_m, square = FALSE) |>
  st_sf(geometry = _) |>
  mutate(Cell = row_number())
Hexes <- mutate(Hexes, Farm = Pc_unique$Farm[st_nearest_feature(st_centroid(Hexes), Pc_unique)])
Cell_pieces <- st_intersection(select(Hexes, Cell), Grid_lc) |>
  mutate(M2 = as.numeric(st_area(geometry))) |>
  st_drop_geometry()
Cell_comp <- summarise_shares(Cell_pieces, "Cell") |>
  left_join(summarise(Cell_pieces, Grid_layer = if_else(sum(M2 * (Lc_period == "ubc")) >= sum(M2) / 2, "ubc", "middle"), .by = Cell), by = "Cell", relationship = "one-to-one")
Hexes <- inner_join(Hexes, filter(Cell_comp, Digitized_pct >= Min_digitized_pct), by = "Cell", relationship = "one-to-one")
Hexes <- bind_cols(Hexes, centre_distances(st_centroid(st_geometry(Hexes)), Grid_lc))
cat("Cells:", nrow(Hexes), "(", sum(Hexes$Grid_layer == "ubc"), "mostly from the 'ubc' layer ); digitized share of a cell, minimum", round(min(Hexes$Digitized_pct), 1), "%, maximum", round(max(Hexes$Digitized_pct), 1), "%\n")

## Labels from the plurality rule and from the grid classifier trained on all surveyed points, with the classifier's probability for each habitat
Cell_probs <- Classifiers[[Grid_classifier]](Train, st_drop_geometry(Hexes))[, names(Habitat_labels)]
Hexes <- Hexes |> mutate(Plurality = plurality_label(Hexes), Classified = prob_label(Cell_probs), P_max = apply(Cell_probs, 1, max)) |> bind_cols(as_tibble(Cell_probs) |> rename_with(\(x) paste0("P_", x)))
Hexes |>
  st_drop_geometry() |>
  select(Cell, Farm, Grid_layer, Pasture_50, all_of(Comp_cols), Dist_lf, Dist_dt, Dist_forest, Plurality, Classified, starts_with("P_")) |>
  mutate(across(c(Pasture_50, all_of(Comp_cols), Dist_lf, Dist_dt, Dist_forest), \(x) round(x, 2)), across(starts_with("P_"), \(x) round(x, 3))) |>
  arrange(Cell) |>
  write_csv(Cells_csv)

## Grid cells against the surveyed discs: share of each that is pure, and the mean local shares
Coverage <- bind_rows(Train |> mutate(Set = "Surveyed discs"), st_drop_geometry(Hexes) |> mutate(Set = "Grid cells")) |>
  mutate(Pure = pmax(Forest_50, Pasture_50, Lf_50, Dt_area_50) >= Pure_pct) |>
  summarise(N = n(), Pct_pure = 100 * mean(Pure), Forest_mean = mean(Forest_50), Pasture_mean = mean(Pasture_50), Lf_mean = mean(Lf_50), Dt_area_mean = mean(Dt_area_50), Dt_cw_mean = mean(Dt_cw_50), Pct_any_lf = 100 * mean(Lf_50 > 0), .by = Set)
print(Coverage)
write_csv(mutate(Coverage, across(-c(Set, N), \(x) round(x, 1))), Coverage_csv)

## Google Earth files: the flagged points not yet reviewed in one, the forage banks near surveyed points in another; the cells at least Mask_other_pct 'other' cover (water, roads, buildings, crops, bare ground, shrub) were checked in Google Earth (user, 2026-11-27: nothing worrisome, masking kept as is) and the 7 canopy-height-map flags gave no digitizing changes, so neither is written any more
Mask_cells <- filter(Hexes, Other_50 >= Mask_other_pct)
cat("Cells at least", Mask_other_pct, "% other:", nrow(Mask_cells), "\n")
Reviewed_ids <- readxl::read_excel(Review_xlsx, Review_sheet, col_types = "text")$Point |>
  str_extract_all("[A-Z]+-[A-Z]+-M-[A-Za-z0-9]+_[0-9]+(-[A-Z])?(_\\([0-9]+\\))?") |>
  unlist() |>
  unique() |>
  setdiff(Rereview_ids)
stopifnot(all(Rereview_ids %in% Flag_points$Id_survey))
Gaica_habitats <- readxl::read_excel(Gaica_xlsx, "Base_de_datos") |>
  count(Id_survey = ID_punto_conteo_ESTANDARIZADO, Habitat, sort = TRUE) |>
  summarise(Gaica = paste0(Habitat, " ", n, collapse = ", "), .by = Id_survey)
## Cast through MULTIPOLYGON so every part is kept (a direct cast of the mixed geometry column keeps only the first part of each multipolygon)
Forbanks <- Uncropped |>
  filter(lc_typ == "forbanks") |>
  mutate(Area_m2 = as.numeric(st_area(geom))) |>
  st_cast("MULTIPOLYGON") |>
  st_cast("POLYGON", warn = FALSE)
Forbank_hits <- st_join(select(Pc_locs, Id_survey, Farm) |> st_buffer(Disc_m), select(Forbanks, lc_id), left = FALSE) |>
  st_drop_geometry() |>
  distinct() |>
  left_join(Gaica_habitats, by = "Id_survey", relationship = "many-to-one")
Forbank_near <- Forbanks |>
  semi_join(Forbank_hits, by = "lc_id") |>
  left_join(summarise(Forbank_hits, Points = paste(Id_survey, collapse = ", "), .by = lc_id), by = "lc_id", relationship = "many-to-one") |>
  arrange(lc_id) |>
  mutate(Name = paste(lc_id, "forage bank"), Description = sprintf("<b>Forage bank</b> %s, %.0f m2<br><b>Layer:</b> %s, imagery %s (data year %s)<br><b>Points within %d m:</b> %s", lc_id, Area_m2, Lc_period, substr(image_date, 1, 10), data_year, Disc_m, Points))
Forbank_points <- Pc_locs |>
  filter(Id_survey %in% Forbank_hits$Id_survey) |>
  left_join(arrange(Disc, Lc_layer != "middle") |> distinct(Id_survey, Habitat_split, Lc_layer, Forbank_50) |> slice_head(n = 1, by = Id_survey), by = "Id_survey", relationship = "one-to-one") |>
  left_join(summarise(Forbank_hits, Forbanks = paste(lc_id, collapse = ", "), Gaica = first(Gaica), .by = Id_survey), by = "Id_survey", relationship = "one-to-one") |>
  mutate(Description = sprintf("<b>Field habitat:</b> %s<br><b>Forage banks in the 50 m disc:</b> %s (%.0f%% of the disc, layer %s)<br><b>GAICA habitats of the bird records:</b> %s", c(Habitat_labels, Mosaic = "Mosaic")[as.character(Habitat_split)], Forbanks, Forbank_50, Lc_layer, replace_na(Gaica, "no GAICA 2019 records")))
cat("Forage banks entering a surveyed 50 m disc:", n_distinct(Forbank_near$lc_id), "at", nrow(Forbank_points), "points\n")
Forbank_kml <- file.path(tempdir(), "doc.kml")
write_flag_kml(Forbank_points, Hexes[0, ], Forbank_kml, Disc_m, extra_folders = list(`Forage banks within 50 m of a point` = Forbank_near), doc_name = "Forage banks entering a surveyed 50 m disc")
zip(file.path(tempdir(), "forbanks.kmz"), Forbank_kml, flags = "-jq")
file.copy(file.path(tempdir(), "forbanks.kmz"), Forbank_kmz, overwrite = TRUE)
cat("Flagged points already reviewed (left out of the Google Earth file):", sum(Flag_points$Id_survey %in% Reviewed_ids), "of", nrow(Flag_points), "\n")
write_flag_kml(filter(Flag_points, !Id_survey %in% Reviewed_ids), Mask_cells[0, ], Kml_path, Disc_m)

# Grid classifier in detail ----
## Probability scores of the held-out-farm predictions (lower is better): log loss = mean of -log(probability given to the field habitat), floored at 1e-6 so the plurality rule's 0/1 probabilities stay finite; Brier score = mean over points of the summed squared differences between the class probabilities and the field habitat coded 0/1
Classifier_scores <- imap(Lofo, \(p, name) {
  truth <- match(as.character(Train$Habitat_split), colnames(p))
  tibble(Classifier = name, Log_loss = mean(-log(pmax(p[cbind(seq_len(nrow(p)), truth)], 1e-6))), Brier = mean(rowSums((p - outer(truth, seq_len(ncol(p)), "=="))^2)))
}) |>
  list_rbind()
## Calibration of the grid classifier and the random forest: every point-by-habitat probability, binned, against how often that habitat was the field habitat
Calibration_breaks <- c(0, 0.05, 0.2, 0.5, 0.8, 0.95, 1)
Calibration <- imap(Lofo[intersect(c(Grid_classifier, "Random forest, shares + proximity"), names(Lofo))], \(p, name) {
  tibble(Classifier = name, P = as.vector(p), Observed = as.vector(outer(as.character(Train$Habitat_split), colnames(p), "=="))) |>
    mutate(Bin = cut(P, Calibration_breaks, include.lowest = TRUE)) |>
    summarise(N = n(), Mean_p = mean(P), Observed_freq = mean(Observed), .by = c(Classifier, Bin))
}) |>
  list_rbind() |>
  arrange(Classifier, Bin)

## Response curves: one synthetic 50 m disc, otherwise pure pasture at the surveyed pasture points' median distance to forest, changed in one way at a time; the classifiers are refitted on all surveyed points
## Area of a disc of radius r on the far side of a straight line h metres from its centre (h negative: the line is behind the centre)
disc_segment <- \(h, r = Disc_m) { h <- pmin(pmax(h, -r), r); r^2 * acos(h / r) - h * sqrt(r^2 - h^2) }
Stand_density <- Cell_pieces |>
  filter(Cell %in% Hexes$Cell, lc_typ == "distrees", !Crown) |>
  summarise(Density = sum(M2 * Canopy_weight) / sum(M2)) |>
  pull(Density)
Pasture_disc <- tibble(Forest_50 = 0, Lf_50 = 0, Dt_area_50 = 0, Dt_cw_50 = 0, Iss_50 = 0, Other_50 = 0, Dist_lf = Centre_cap_m, Dist_dt = Centre_cap_m, Dist_forest = median(Train$Dist_forest[Train$Habitat_split == "Pastizales"]))
Curve_discs <- bind_rows(
  cross_join(Pasture_disc, tibble(Curve = "Dispersed-tree stand covering the centre", X = seq(0, 100, 2))) |> mutate(Dt_area_50 = X, Dt_cw_50 = X * Stand_density, Dist_dt = if_else(X > 0, 0, Centre_cap_m)),
  ## A tree live fence 10 m wide (5 m each side of its line), its line X metres from the centre
  cross_join(Pasture_disc, tibble(Curve = "Tree live fence (10 m wide), line at this distance from the centre", X = seq(0, 60, 1))) |> mutate(Lf_50 = 100 * (disc_segment(X - 5) - disc_segment(X + 5)) / Hex_area_m2, Dist_lf = pmax(X - 5, 0)),
  ## A straight forest edge X metres from the centre, negative when the centre is inside the forest
  cross_join(Pasture_disc, tibble(Curve = "Straight forest edge at this signed distance from the centre", X = seq(-60, 150, 2))) |> mutate(Forest_50 = 100 * disc_segment(X) / Hex_area_m2, Dist_forest = X)
)
Response_curves <- imap(Classifiers[intersect(c(Grid_classifier, "Random forest, shares + proximity"), names(Classifiers))], \(cl, name) {
  bind_cols(select(Curve_discs, Curve, X), as_tibble(cl(Train, Curve_discs)[, names(Habitat_labels)])) |> mutate(Classifier = name)
}) |>
  list_rbind() |>
  pivot_longer(all_of(names(Habitat_labels)), names_to = "Habitat_split", values_to = "P")

## A worked example: the grid cell whose largest class probability is closest to Example_cell_p, with its inputs, linear predictors (log-odds against pasture) and probabilities
Example_cell_p <- 0.6
Example_cell <- st_drop_geometry(Hexes) |>
  filter(Other_50 < Mask_other_pct) |>
  slice_min(abs(P_max - Example_cell_p), n = 1, with_ties = FALSE)
Example_x <- feature_matrix(Example_cell, Centre_features)
Example_eta <- drop(coef(Final_multinom) %*% c(1, Example_x))
Example_detail <- list(Cell = Example_cell$Cell, Farm = Example_cell$Farm, Raw = select(Example_cell, Pasture_50, all_of(Comp_cols), Dist_lf, Dist_dt, Dist_forest), X = Example_x[1, ], Eta = c(Pastizales = 0, Example_eta), P = exp(c(Pastizales = 0, Example_eta)) / sum(exp(c(0, Example_eta))))
stopifnot(all.equal(unname(Example_detail$P[names(Habitat_labels)]), unname(Cell_probs[Hexes$Cell == Example_cell$Cell, names(Habitat_labels)]), tolerance = 1e-6))

# Intervention inputs ----
## Silvopasture over the grid (kept cells only) by type: area, canopy-weighted area and the type's share of all silvopasture canopy, which sets the mix of types added in the silvopasture scenarios
Grid_pieces <- filter(Cell_pieces, Cell %in% Hexes$Cell)
Ssp_mix <- Grid_pieces |>
  mutate(Type = case_when(lc_typ == "livefence" ~ "Live fence", lc_typ == "distrees" & Crown ~ "Isolated-tree crowns", lc_typ == "distrees" ~ "Dispersed-tree stand", lc_typ == "silvopast" ~ "Intensive silvopasture")) |>
  filter(!is.na(Type)) |>
  summarise(Area_ha = sum(M2) / 1e4, Canopy_ha = sum(M2 * Canopy_weight) / 1e4, .by = Type) |>
  mutate(Canopy_share = Canopy_ha / sum(Canopy_ha), Grid_pct = 100 * Area_ha / (nrow(Hexes) * Hex_area_m2 / 1e4)) |>
  arrange(desc(Canopy_ha))
## Area-weighted distribution of dispersed-tree stand canopy density (the canopy weight, trees_perc / 100 where recorded), and the share of a cell taken by live fence or crowns in the cells that have any
weighted_quantiles <- \(x, w, probs = c(0.1, 0.25, 0.5, 0.75, 0.9)) { o <- order(x); cw <- cumsum(w[o]) / sum(w); setNames(map_dbl(probs, \(p) x[o][which(cw >= p)[1]]), paste0("Q", 100 * probs)) }
Stand_pieces <- filter(Grid_pieces, lc_typ == "distrees", !Crown)
Ssp_distributions <- bind_rows(
  as_tibble_row(weighted_quantiles(Stand_pieces$Canopy_weight, Stand_pieces$M2)) |> mutate(Quantity = "Dispersed-tree stand canopy density (0-1), area-weighted"),
  as_tibble_row(quantile(filter(st_drop_geometry(Hexes), Lf_50 > 0)$Lf_50, c(0.1, 0.25, 0.5, 0.75, 0.9)) |> set_names(paste0("Q", c(10, 25, 50, 75, 90)))) |> mutate(Quantity = "Live-fence share of a cell (%), cells with any"),
  Grid_pieces |> filter(lc_typ == "distrees", Crown) |> summarise(Pct = 100 * sum(M2) / Hex_area_m2, .by = Cell) |> pull(Pct) |> quantile(c(0.1, 0.25, 0.5, 0.75, 0.9)) |> set_names(paste0("Q", c(10, 25, 50, 75, 90))) |> as_tibble_row() |> mutate(Quantity = "Isolated-tree crown share of a cell (%), cells with any")
) |>
  relocate(Quantity)
## Live-fence lines of the grid's map (ubc lines inside the ubc extent, middle lines elsewhere) by type, as length shares
Fence_grid <- bind_rows(st_intersection(filter(Fence_lines, Lc_period == "ubc"), Ubc_extent), st_difference(filter(Fence_lines, Lc_period == "middle"), Ubc_extent)) |>
  mutate(Length_m = as.numeric(st_length(geometry)))
Fence_mix <- st_drop_geometry(Fence_grid) |>
  summarise(Km = sum(Length_m) / 1000, .by = Type) |>
  mutate(Length_share = Km / sum(Km))
## Sizes of single features, for placing additions as features anywhere in the pasture rather than as whole cells: dispersed-tree stand area (one polygon of the grid's layers, touching the grid) and live-fence line length
Stand_sizes <- bind_rows(filter(Uncropped, Lc_period == "ubc"), filter(Uncropped, Lc_period == "middle") |> st_difference(Ubc_extent)) |>
  filter(lc_typ == "distrees", !Crown) |>
  st_filter(st_union(Hexes)) |>
  mutate(Ha = as.numeric(st_area(geom)) / 1e4)
Ssp_distributions <- bind_rows(Ssp_distributions,
  as_tibble_row(quantile(Stand_sizes$Ha, c(0.1, 0.25, 0.5, 0.75, 0.9)) |> set_names(paste0("Q", c(10, 25, 50, 75, 90)))) |> mutate(Quantity = "Dispersed-tree stand size (ha), per polygon"),
  as_tibble_row(quantile(Fence_grid$Length_m, c(0.1, 0.25, 0.5, 0.75, 0.9)) |> set_names(paste0("Q", c(10, 25, 50, 75, 90)))) |> mutate(Quantity = "Live-fence line length (m), per line"))
## Pasture eligible for an intervention (user, 2026-11-27): any digitized pasture in a cell that is not masked, so additions can take part of a cell's pasture and span cells; for comparison, the pasture in cells at least Majority_pasture_pct pasture (the earlier whole-cell rule)
Majority_pasture_pct <- 50
Eligible <- st_drop_geometry(Hexes) |>
  mutate(Eligible = Other_50 < Mask_other_pct & Pasture_50 > 0, Pasture_ha = Pasture_50 / 100 * Hex_area_m2 / 1e4) |>
  summarise(Cells = n(), Eligible_cells = sum(Eligible), Eligible_pasture_ha = sum(Eligible * Pasture_ha), Majority_pasture_ha = sum(Eligible * (Pasture_50 >= Majority_pasture_pct) * Pasture_ha), Grid_ha = n() * Hex_area_m2 / 1e4, .by = Farm)
print(Ssp_mix)
print(Ssp_distributions)
saveRDS(list(Scores = Classifier_scores, Calibration = Calibration, Response_curves = Response_curves, Stand_density = Stand_density, Pasture_disc = Pasture_disc, Example = Example_detail,
             Ssp_mix = Ssp_mix, Ssp_distributions = Ssp_distributions, Fence_mix = Fence_mix, Eligible = Eligible, Majority_pasture_pct = Majority_pasture_pct, Mask_other_pct = Mask_other_pct), "Derived/Excels/Grid_landcover/Grid_classifier_detail.rds")
## Scenario inputs; the grid's map keeps only the columns the scenarios read, and fence lines that cross between ubc and middle extents stay as the pieces in each
Lib_fences <- Fence_grid |> st_collection_extract("LINESTRING") |> st_cast("MULTILINESTRING") |> st_cast("LINESTRING", warn = FALSE) |> mutate(Length_m = as.numeric(st_length(geometry))) |> filter(Length_m > 0) |> select(lc_id, Lc_period, Type, Length_m)
Lib_stands <- Stand_sizes |> st_collection_extract("POLYGON") |> st_cast("MULTIPOLYGON") |> st_cast("POLYGON", warn = FALSE) |> mutate(Area_m2 = as.numeric(st_area(geom))) |> select(lc_id, Lc_period, Canopy_weight, Area_m2)
unlink(Grid_gpkg)
st_write(select(Hexes, Cell, Farm, Grid_layer, Digitized_pct, Pasture_50, all_of(Comp_cols), Dist_lf, Dist_dt, Dist_forest, Classified, starts_with("P_")), Grid_gpkg, "cells", quiet = TRUE)
st_write(select(Grid_lc, Lc_period, lc_typ, lc_typ2, Crown, Canopy_weight), Grid_gpkg, "grid_lc", quiet = TRUE, append = TRUE)
st_write(select(Pc_unique, Id_survey, Farm), Grid_gpkg, "points", quiet = TRUE, append = TRUE)
st_write(Lib_stands, Grid_gpkg, "stand_library", quiet = TRUE, append = TRUE)
st_write(Lib_fences, Grid_gpkg, "fence_library", quiet = TRUE, append = TRUE)
saveRDS(list(Classifier = Final_multinom, Features = Centre_features, Iss_canopy_weight = Iss_canopy_weight, Prox_scale_m = Prox_scale_m, Centre_cap_m = Centre_cap_m, Buffer_m = Buffer_m, Disc_m = Disc_m,
             Hex_area_m2 = Hex_area_m2, Mask_other_pct = Mask_other_pct, Ssp_mix = Ssp_mix, Habitats = names(Habitat_labels)), Grid_inputs_rds)

# Google Earth file of the digitized land cover ----
## The uncropped layers as digitized (live fences and isolated trees already buffered into polygons), not the grid's dissolved map; the 'middle' layer is shown on opening, 'ubc' and 'past' are ticked on in Google Earth; above them, the live-fence lines by type and the legend
Lc_legend <- bind_rows(tibble(Group = "Land-cover polygons", Code = names(Lc_kml_cols), Color = unname(Lc_kml_cols), Meaning = Lc_class_meaning[names(Lc_kml_cols)]),
                       tibble(Group = "Live-fence lines", Code = names(Fence_cols), Color = unname(Fence_cols), Meaning = Fence_meaning[names(Fence_cols)])) |>
  mutate(Row = row_number())
write_csv(select(Lc_legend, -Row), Lc_legend_csv)
Legend_plot <- ggplot(Lc_legend, aes(y = -Row)) +
  geom_tile(data = filter(Lc_legend, Group == "Land-cover polygons"), aes(x = 0, fill = Color), width = 0.8, height = 0.8, colour = "grey30") +
  geom_segment(data = filter(Lc_legend, Group == "Live-fence lines"), aes(x = -0.4, xend = 0.4, yend = -Row, colour = Color), linewidth = 2.5) +
  geom_text(aes(x = 0.7, label = paste0(Code, ": ", str_remove(Meaning, "^[^:]*: "))), hjust = 0, size = 3) +
  scale_fill_identity() + scale_colour_identity() + coord_cartesian(xlim = c(-0.5, 14), clip = "off") + theme_void()
ggsave(Lc_legend_png, Legend_plot, width = 6, height = 0.22 * nrow(Lc_legend) + 0.2, dpi = 110, bg = "white")
print(Legend_plot)
write_landcover_kml(Uncropped, Lc_kml_path, Lc_kml_cols, Lc_kml_alpha, layer_order = c("middle", "ubc", "past"), fence_lines = Fence_lines, fence_cols = Fence_cols, fence_on = c("F", "Untyped"), legend_href = basename(Lc_legend_png))
cat("Land-cover KML:", Lc_kml_path, "\n")

# Example farm maps ----
Example_farm <- Example_farm %||% (Train |> distinct(Farm, Id_survey, Habitat_split) |> filter(n_distinct(Habitat_split) == 4, .by = Farm) |> count(Farm, sort = TRUE) |> slice(1) |> pull(Farm))
Farm_hex <- filter(Hexes, Farm == Example_farm)
Farm_pts <- filter(Pc_unique, Farm == Example_farm) |>
  left_join(distinct(Disc, Id_survey, Habitat_split), by = "Id_survey", relationship = "one-to-one") |>
  mutate(Habitat = factor(c(Habitat_labels, Mosaic = "Mosaic")[as.character(Habitat_split)], levels = names(Habitat_shapes)))
Farm_lc <- st_intersection(Grid_lc, st_union(Farm_hex)) |>
  mutate(Class = factor(case_when(lc_typ2 == "forest" ~ "Forest", lc_typ == "livefence" ~ "Live fence", lc_typ == "distrees" & Canopy_weight >= 0.5 ~ "Dispersed-tree canopy", lc_typ == "distrees" ~ "Dispersed-tree stand, open",
                                  lc_typ %in% c("silvopast", "forbanks") ~ "Intensive silvopasture / forage bank", lc_typ2 == "intpast" ~ "Pasture", .default = "Other"), levels = names(Class_cols)))
Map_theme <- theme_void() + theme(legend.position = "right", plot.title = element_text(size = 11), legend.text = element_text(size = 9), legend.title = element_text(size = 10))
Point_layer <- \(size = 2) list(geom_sf(data = filter(Farm_pts, !is.na(Habitat)), aes(shape = Habitat), size = size, fill = "white", colour = "black", stroke = 0.6), scale_shape_manual(values = Habitat_shapes, drop = TRUE), labs(shape = "Point count\n(field habitat)"))
Map_lc <- ggplot() +
  geom_sf(data = Farm_lc, aes(fill = Class), colour = NA) +
  geom_sf(data = Farm_hex, fill = NA, colour = "grey20", linewidth = 0.15) +
  Point_layer(2.5) +
  scale_fill_manual(values = Class_cols) +
  labs(fill = "Digitized land cover") +
  Map_theme
ggsave(file.path(Fig_dir, "Example_farm_landcover.png"), Map_lc, width = 8, height = 6, dpi = 300, bg = "white")
print(Map_lc)

hex_panel <- function(column, title, palette, limits = c(0, 100), direction = 1) {
  ggplot(Farm_hex) +
    geom_sf(aes(fill = .data[[column]]), colour = "white", linewidth = 0.1) +
    geom_sf(data = Farm_pts, size = 0.6, colour = "black") +
    scale_fill_distiller(palette = palette, direction = direction, limits = limits) +
    labs(title = title, fill = NULL) +
    Map_theme
}
Map_cont <- hex_panel("Forest_50", "a) Forest (%)", "Greens") + hex_panel("Lf_50", "b) Live fence (%)", "Oranges", limits = c(0, max(Farm_hex$Lf_50))) +
  hex_panel("Dt_cw_50", "c) Dispersed-tree canopy (%)", "Greens", limits = c(0, max(Farm_hex$Dt_cw_50))) + hex_panel("Dist_forest", "d) Distance to forest edge (m)", "RdBu", limits = c(-1, 1) * max(abs(Farm_hex$Dist_forest))) +
  hex_panel("Dist_lf", "e) Distance to live fence (m)", "Oranges", limits = c(0, Centre_cap_m), direction = -1) + hex_panel("Dist_dt", "f) Distance to dispersed trees (m)", "Greens", limits = c(0, Centre_cap_m), direction = -1) +
  plot_layout(ncol = 2)
ggsave(file.path(Fig_dir, "Example_farm_continuous.png"), Map_cont, width = 9, height = 11, dpi = 300, bg = "white")
print(Map_cont)

label_panel <- function(column, title) {
  ggplot(mutate(Farm_hex, Label = factor(Habitat_labels[as.character(.data[[column]])], levels = Habitat_labels))) +
    geom_sf(aes(fill = Label), colour = "white", linewidth = 0.1, show.legend = TRUE, key_glyph = "rect") +
    Point_layer(1.6) +
    scale_fill_manual(values = Label_cols, drop = FALSE) +
    labs(title = title, fill = "Cell label") +
    Map_theme
}
Map_cat <- label_panel("Plurality", "a) Plurality rule") + label_panel("Classified", "b) Penalized multinomial classifier") +
  (ggplot(Farm_hex) + geom_sf(aes(fill = P_max), colour = "white", linewidth = 0.1) + geom_sf(data = Farm_pts, size = 0.6, colour = "black") +
     scale_fill_distiller(palette = "Purples", direction = 1, limits = c(0.25, 1)) + labs(title = "c) Probability of the classifier's label", fill = NULL) + Map_theme) +
  plot_layout(ncol = 2, guides = "collect")
ggsave(file.path(Fig_dir, "Example_farm_categorical.png"), Map_cat, width = 9, height = 9, dpi = 300, bg = "white")
print(Map_cat)

# Report ----
cat("Example farm:", Example_farm, "with", nrow(Farm_pts), "point counts and", nrow(Farm_hex), "cells\n")
print(table(Field = Train$Habitat_split, Predicted = Lofo_pred))
print(Cluster_table)
