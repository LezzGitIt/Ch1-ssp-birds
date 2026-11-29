## PhD birds in silvopastoral landscapes ##
# Apply the land-cover corrections in Data/Landcover_edits/ to the digitized land-cover source files that Farm_diversity's land-cover extraction reads, so both chapters see the same corrected layers: attribute edits listed in Attribute_edits.xlsx ('Edits' sheet: one row per lc_id and field) and shapes drawn in Google Earth Pro (a KMZ with one folder per layer).
# Attribute rows with a blank status are applied, and so are rows marked 'deferred ...' (edits that only make sense together with drawn shapes) when a KMZ is imported in the same run; the script then marks them 'applied <date>'. A KMZ already named in the CHANGELOG is not imported again.
# Before writing, the whole source folder is copied to a dated backup beside it, and an entry is appended to the folder's CHANGELOG.md. After writing, every file is re-read and checked: the edited features changed as asked, and every other feature, attribute and geometry is unchanged.
# Run order: this script, then Farm_diversity's land-cover extraction for each period, then the silvopasture-canopy and grid land-cover scripts.

# Load libraries ----
library(sf)
library(tidyverse)
library(readxl)

# Configuration ----
Src_dir <- "../../Mentorship/Digitization_Mathilde/Final_docs/final_shp_for_natalia/current_docs"
Edits_xlsx <- "Data/Landcover_edits/Attribute_edits.xlsx"
Edits_sheet <- "Edits"
## Source file of each lc_id prefix (see the CHANGELOG entry of 2026-11-25 that created lc_id)
Prefix_files <- c(M = "Lc_middle_final.gpkg", U = "Lc_ubc_final.gpkg", P = "Lc_past_final.gpkg", H = "landcovers_el_hatico_final.gpkg",
                  LM = "linear_middle_final/linear_middle_final.shp", LU = "linear_ubc_final/linear_middle_ubc_final.shp", LP = "linear_past_final/linear_past_final.shp",
                  T = "individual_trees_final/individual_trees_final.shp")
Editable_fields <- c("lc_typ", "trees_perc", "tree_shrub", "forest_typ", "crop_typ", "remove")
Allowed_values <- list(lc_typ = c("forest", "distrees", "livefence", "intpast", "silvopast", "forbanks", "setosfor", "crops", "shrub", "water", "devland", "bareground"),
                       tree_shrub = c("T", "S", "F"), crop_typ = c("bamboo", "fruit", "palm", "shrub", "tree"), remove = "yes")
Today <- as.character(Sys.Date())
Backup_dir <- file.path(dirname(Src_dir), paste0("backup_", Today, "_before_landcover_edits_", format(Sys.time(), "%H%M")))
Changelog <- file.path(Src_dir, "CHANGELOG.md")

## Drawn shapes, one KMZ per import (set Shapes_kmz to NULL to apply attribute edits only); imported KMZs are moved to Data/Landcover_edits/Imported/; so far: Practice_edits.kmz (2026-11-26; its 3 ubc-folder shapes at MB-M-EPO1 skipped, as ubc does not digitize that farm), then EPO1_ubc_to_middle.kmz (those 3 shapes moved to a middle folder, user 2026-11-26), then Ubc_to_middle_unillanos.kmz (the 25 ubc-folder shapes at MB-M-LRO1, MB-M-A and MB-M-EPO3, copied into a 'middle only' folder), then LC_edits_rd2.kmz (second review round, 2026-11-26), then LC_edits_rd3.kmz (third review round, 2026-11-27: 5 shapes on GAICA 2019 farms in one folder named after the file, read as a middle folder)
Shapes_kmz <- "Data/Landcover_edits/Imported/LC_edits_rd3.kmz"
Work_crs <- 3116 # MAGNA-SIRGAS Colombia Bogota (metres) for the geometry operations; the source files stay in EPSG 4686
## Layers each Google Earth folder edits (user, 2026-11-26): 'middle' shapes go into middle and ubc (ubc only where its layer has features under the shape), 'ubc' shapes into ubc only, except on farms where Unillanos surveyed in 2019 (read from middle), where ubc shapes also go into middle (user, 2026-11-26): those are imported again from a 'middle only' folder; the 'Trees' subfolder is part of 'middle'
Folder_layers <- list(middle = c("middle", "ubc"), trees = c("middle", "ubc"), ubc = "ubc", past = "past", middle_only = "middle")
## Folders named otherwise that stand for one of the folders above (lower case)
Folder_aliases <- c(lc_edits_rd3 = "middle")
Layer_cover_share <- 0.5
Layer_prefixes <- tribble(~Layer, ~Poly, ~Line,
                          "middle", "M", "LM",
                          "ubc", "U", "LU",
                          "past", "P", "LP")
## Shape name (first word, lower case; a canopy % may follow in the name or the description) → class; 'remove fence' adds nothing and only removes the fence it traces
Shape_classes <- c(dis_tree = "distrees", dis_trees = "distrees", trees = "distrees", tree = "tree", forest = "forest", crops = "crops", developed = "devland", pasture = "intpast", sspi = "silvopast",
                   `live fence` = "livefence", lf = "livefence", `lf - t` = "livefence", `rm lf` = "remove fence", other = "remove fence")
Crown_radius_m <- 4 # tree pins drawn in a folder that edits only some periods (ubc only, middle only) become crown polygons of this radius (as Farm_diversity buffers tree points), because the tree file is shared by all periods
Strip_radius_m <- 4 # a drawn dispersed-tree line becomes a strip of dispersed trees this many metres each side
Trace_m <- 5 # a fence within this distance of a drawn line is traced by it
Trace_whole_share <- 0.8 # a drawn line tracing at least this share of a fence replaces the whole fence, otherwise only the traced stretch
Trace_min_m <- 15 # traced stretches shorter than this (a drawn line crossing a fence) are left alone
Min_part_m2 <- 1 # polygon pieces left smaller than this by a drawn polygon are dropped
Min_line_m <- 5 # fence pieces left shorter than this are dropped

# Edits to apply ----
Import_shapes <- !is.null(Shapes_kmz) && !any(str_detect(read_lines(Changelog), fixed(basename(Shapes_kmz))))
if (!is.null(Shapes_kmz) && !Import_shapes) cat(basename(Shapes_kmz), "is already in the CHANGELOG; drawn shapes not imported again\n")
Edits_all <- read_excel(Edits_xlsx, Edits_sheet, col_types = "text")
Edits <- Edits_all |>
  mutate(Row = row_number() + 1) |>
  filter(is.na(status) | (Import_shapes & str_starts(status, "deferred"))) |>
  mutate(Prefix = str_extract(lc_id, "^[A-Z]+"), File = file.path(Src_dir, Prefix_files[Prefix]))
stopifnot("Unknown lc_id prefix" = !anyNA(Edits$File), "Unknown field" = all(Edits$field %in% Editable_fields),
          "Value not allowed" = all(pmap_lgl(Edits, \(field, new_value, ...) is.null(Allowed_values[[field]]) || new_value %in% Allowed_values[[field]])),
          "An lc_id is both removed and edited" = !any(Edits$lc_id[Edits$field == "remove"] %in% Edits$lc_id[Edits$field != "remove"]),
          "Duplicated lc_id and field" = !anyDuplicated(select(Edits, lc_id, field)))
if (nrow(Edits) == 0 && !Import_shapes) stop("No edits to apply (every row has a status and no new KMZ)")
cat("Attribute edits to apply:", nrow(Edits), "rows in", n_distinct(Edits$File), "files\n")

## Drawn shapes, one row each, with the layers it edits and what it becomes
if (Import_shapes) {
  Kml <- paste0("/vsizip/", Shapes_kmz, "/doc.kml")
  Shapes <- map(st_layers(Kml)$name, \(l) st_read(Kml, l, quiet = TRUE) |> mutate(Folder = coalesce(Folder_aliases[str_to_lower(l)], str_to_lower(l)))) |>
    bind_rows() |>
    st_zm() |>
    st_transform(Work_crs) |>
    mutate(Shape_id = row_number(), Geom_type = as.character(st_geometry_type(geometry)),
           Key = str_to_lower(str_trim(str_remove(Name, "[0-9]+ *%?.*$"))), Class = Shape_classes[Key],
           Perc = as.numeric(coalesce(str_extract(Name, "[0-9]+(?= *%?$)"), str_extract(Description, "[0-9]+(?= *%)"))))
  stopifnot("Shape name without a class" = !anyNA(Shapes$Class), "Folder without a layer" = all(Shapes$Folder %in% names(Folder_layers)),
            "Unexpected shape" = with(Shapes, all(case_when(Geom_type == "POINT" ~ Class %in% c("tree", "distrees"), Geom_type == "LINESTRING" ~ Class %in% c("distrees", "livefence", "remove fence"), Geom_type == "POLYGON" ~ Class != "remove fence", .default = FALSE))))
  cat("Drawn shapes:", nrow(Shapes), "\n"); print(count(st_drop_geometry(Shapes), Folder, Class, Geom_type))
}

# Functions ----
## Name an sf object's geometry column (the gpkg files call it geom, the shapefiles geometry)
set_geometry_name <- function(x, name) {
  st_geometry(x) <- name
  x
}

## Next free lc_ids for a prefix (four digits, as created on 2026-11-25)
next_ids <- function(existing, prefix, n) {
  if (n == 0) return(character(0))
  existing <- existing[!is.na(existing) & str_detect(existing, paste0("^", prefix, "[0-9]{4}$"))]
  start <- max(as.integer(str_remove(existing, prefix))) + 1
  sprintf("%s%04d", prefix, start + seq_len(n) - 1)
}

## The polygon part of a geometry, as one MULTIPOLYGON (a difference can leave slivers of lines or points in a geometry collection)
polygon_part <- function(geom) {
  g <- st_sfc(geom, crs = Work_crs)
  if (inherits(geom, "GEOMETRYCOLLECTION")) g <- st_union(suppressWarnings(st_collection_extract(g, "POLYGON")))
  if (st_is_empty(g)) return(st_multipolygon())
  st_cast(g, "MULTIPOLYGON")[[1]]
}

## Polygons of one layer after the drawn polygons (largest first, so smaller drawn shapes cut into larger ones) replace what lies under them; each new polygon copies the region, imagery date and data year of the polygon it covers most (agreed rule 4)
replace_polygons <- function(polys, drawn, prefix) {
  drawn <- arrange(drawn, desc(as.numeric(st_area(geometry))))
  new_ids <- next_ids(polys$lc_id, prefix, nrow(drawn))
  reduce(seq_len(nrow(drawn)), \(p, i) {
    d <- st_geometry(drawn[i, ])
    hit <- which(lengths(st_intersects(p, d)) > 0)
    overlap <- if (length(hit)) as.numeric(st_area(st_intersection(st_geometry(p[hit, ]), d))) else numeric(0)
    template <- p[if (length(hit) && max(overlap) > 0) hit[which.max(overlap)] else st_nearest_feature(d, p), ]
    new <- template |>
      mutate(lc_typ = drawn$lc_typ[i], trees_perc = as(drawn$trees_perc[i], class(p$trees_perc)[1]), forest_typ = NA, crop_typ = NA, poly_num = NA, lc_id = new_ids[i], Edited = TRUE)
    st_geometry(new) <- st_cast(d, "MULTIPOLYGON")
    cut <- map(hit, \(j) polygon_part(st_difference(st_make_valid(st_geometry(p)[j])[[1]], d[[1]])))
    keep <- map_lgl(cut, \(g) !st_is_empty(g) && as.numeric(st_area(st_sfc(g, crs = Work_crs))) >= Min_part_m2)
    st_geometry(p)[hit[keep]] <- st_sfc(cut[keep], crs = Work_crs)
    p$Edited[hit[keep]] <- TRUE
    if (any(!keep)) p <- p[-hit[!keep], ]
    bind_rows(p, new)
  }, .init = mutate(polys, Edited = FALSE))
}

## Fence lines of one layer after drawn lines remove the fences they trace (whole fence if traced for at least Trace_whole_share of its length, else only a traced stretch of at least Trace_min_m), new drawn fences are added, and drawn polygons remove the fence stretches under them
replace_lines <- function(lines, drawn_lines, new_fences, drawn_polys, prefix) {
  lines <- mutate(lines, Edited = FALSE)
  if (nrow(drawn_lines)) {
    zone <- st_union(st_buffer(st_geometry(drawn_lines), Trace_m))
    traced_m <- map_dbl(st_geometry(lines), \(g) sum(as.numeric(st_length(st_intersection(st_sfc(g, crs = Work_crs), zone)))))
    share <- traced_m / as.numeric(st_length(lines))
    lines <- lines[!(share >= Trace_whole_share), ]
    stretch <- which(traced_m[!(share >= Trace_whole_share)] >= Trace_min_m)
    st_geometry(lines)[stretch] <- st_sfc(map(stretch, \(j) st_difference(st_geometry(lines)[[j]], zone[[1]])), crs = Work_crs)
    lines$Edited[stretch] <- TRUE
  }
  if (nrow(new_fences)) {
    new <- lines[rep(1, nrow(new_fences)), ] |> mutate(tree_shrub = new_fences$tree_shrub, lc_id = NA_character_, Edited = TRUE)
    st_geometry(new) <- st_geometry(new_fences)
    lines <- bind_rows(lines, new)
  }
  if (nrow(drawn_polys)) {
    under <- which(lengths(st_intersects(lines, st_union(drawn_polys))) > 0)
    st_geometry(lines)[under] <- st_sfc(map(under, \(j) st_difference(st_geometry(lines)[[j]], st_union(drawn_polys)[[1]])), crs = Work_crs)
    lines$Edited[under] <- TRUE
  }
  ## Split multi-part results into single lines (the first piece keeps the fence's lc_id) and drop empty or tiny pieces
  parts <- lines |>
    filter(!st_is_empty(geometry)) |>
    st_cast("MULTILINESTRING", warn = FALSE) |>
    st_cast("LINESTRING", warn = FALSE) |>
    filter(as.numeric(st_length(geometry)) >= Min_line_m) |>
    mutate(Piece = row_number(), .by = lc_id)
  needs_id <- is.na(parts$lc_id) | parts$Piece > 1
  parts$lc_id[needs_id] <- next_ids(parts$lc_id, prefix, sum(needs_id))
  parts$Edited[needs_id] <- TRUE
  select(parts, -Piece)
}

## Write one edited file in place (same layer and format) from the work CRS, re-read it and check that the features not edited are unchanged
write_checked <- function(edited, file) {
  layer <- st_layers(file)$name[1]
  before <- st_read(file, layer, quiet = TRUE)
  untouched_ids <- edited$lc_id[!edited$Edited]
  out <- bind_rows(filter(before, lc_id %in% untouched_ids), st_transform(filter(edited, Edited), st_crs(before)) |> set_geometry_name(attr(before, "sf_column"))) |>
    select(all_of(names(before))) |>
    arrange(lc_id)
  if ("area" %in% names(out)) out$area[out$lc_id %in% edited$lc_id[edited$Edited]] <- as.numeric(st_area(st_transform(filter(out, lc_id %in% edited$lc_id[edited$Edited]), Work_crs)))
  st_write(out, file, layer = layer, delete_layer = TRUE, quiet = TRUE)
  if (str_ends(file, "[.]shp")) unlink(str_replace(file, "[.]shp$", ".qix"))
  reread <- st_read(file, layer, quiet = TRUE)
  same <- \(x) filter(x, lc_id %in% untouched_ids) |> arrange(lc_id)
  stopifnot("lc_id not unique" = !anyDuplicated(reread$lc_id), "Feature count" = nrow(reread) == nrow(edited),
            "Untouched attributes changed" = identical(map(st_drop_geometry(same(reread)), as.character), map(st_drop_geometry(same(before)), as.character)),
            "Untouched geometries changed" = identical(st_as_binary(st_geometry(same(reread))), st_as_binary(st_geometry(same(before)))))
  tibble(File = basename(file), Before = nrow(before), After = nrow(reread), Removed = sum(!before$lc_id %in% reread$lc_id), New = sum(!reread$lc_id %in% before$lc_id),
         Changed = sum(edited$Edited & edited$lc_id %in% before$lc_id))
}

# Apply ----
## Attribute edits: each file read, every lc_id checked to exist once, edits applied, written in place (same layer, same format), re-read and verified
apply_file_edits <- function(file, edits) {
  layer <- st_layers(file)$name[1]
  before <- st_read(file, layer, quiet = TRUE)
  missing <- setdiff(edits$lc_id, before$lc_id)
  if (length(missing) > 0 || anyDuplicated(before$lc_id[before$lc_id %in% edits$lc_id])) stop("lc_id missing or not unique in ", basename(file), ": ", paste(missing, collapse = ", "))
  changes <- filter(edits, field != "remove") |>
    mutate(Old_value = map2_chr(lc_id, field, \(id, f) as.character(before[[f]][before$lc_id == id])))
  after <- reduce(seq_len(nrow(changes)), \(x, i) {
    x[[changes$field[i]]][x$lc_id == changes$lc_id[i]] <- as(changes$new_value[i], class(before[[changes$field[i]]])[1])
    x
  }, .init = before) |>
    filter(!lc_id %in% edits$lc_id[edits$field == "remove"])
  st_write(after, file, layer = layer, delete_layer = TRUE, quiet = TRUE)
  ## A shapefile's spatial index (.qix) would be stale after the write; QGIS rebuilds it
  if (str_ends(file, "[.]shp")) unlink(str_replace(file, "[.]shp$", ".qix"))
  reread <- st_read(file, layer, quiet = TRUE)
  untouched <- \(x) filter(x, !lc_id %in% edits$lc_id) |> arrange(lc_id)
  stopifnot("Feature count" = nrow(reread) == nrow(before) - sum(edits$field == "remove"),
            "Untouched attributes changed" = identical(map(st_drop_geometry(untouched(reread)), as.character), map(st_drop_geometry(untouched(before)), as.character)),
            "Untouched geometries changed" = identical(st_as_binary(st_geometry(untouched(reread))), st_as_binary(st_geometry(untouched(before)))),
            "Edited value not written" = all(map2_lgl(changes$lc_id, seq_len(nrow(changes)), \(id, i) as.character(reread[[changes$field[i]]][reread$lc_id == id]) == changes$new_value[i])))
  bind_rows(mutate(changes, File = basename(file)), filter(edits, field == "remove") |> mutate(Old_value = "present", File = basename(file)))
}

if (dir.exists(Backup_dir)) stop("Backup folder already exists: ", Backup_dir)
dir.create(Backup_dir)
file.copy(list.files(Src_dir, full.names = TRUE), Backup_dir, recursive = TRUE)
Applied <- map(split(Edits, Edits$File), \(e) apply_file_edits(first(e$File), e)) |> list_rbind()
if (nrow(Applied)) print(select(Applied, File, lc_id, field, Old_value, new_value))

## Drawn shapes, layer by layer, after the attribute edits (so the deferred class changes sit under the drawn patches)
if (Import_shapes) {
  read_work <- \(file) st_read(file.path(Src_dir, file), quiet = TRUE) |> st_transform(Work_crs) |> set_geometry_name("geometry")
  Trees_file <- file.path(Src_dir, Prefix_files[["T"]])
  ## What each shape becomes: polygons (drawn polygons, dispersed-tree lines as strips, tree pins of folders that edit only some periods as crowns), traced lines, new fences and new tree pins
  Shape_parts <- Shapes |>
    mutate(Layers = Folder_layers[Folder], Pin = Geom_type == "POINT", Ubc_only = !map_lgl(Layers, \(l) "middle" %in% l), Crown = Pin & !map_lgl(Layers, \(l) all(c("middle", "ubc") %in% l)))
  Drawn_polys <- Shape_parts |>
    filter(Geom_type == "POLYGON" | (Geom_type == "LINESTRING" & Class == "distrees") | Crown) |>
    mutate(## A drawn tree polygon or a pin of a folder that edits only some periods is a crown (dispersed trees without trees_perc, read as 100% canopy crown); drawn dispersed trees take the % given, else 100% (agreed rule 1); live-fence polygons keep their % as trees_perc
           lc_typ = if_else(Class %in% c("tree", "distrees") & (Pin | Class == "tree"), "distrees", Class),
           trees_perc = case_when(Class == "tree" | Pin ~ NA, Class == "distrees" ~ coalesce(Perc, 100), Class == "livefence" ~ Perc, .default = NA))
  Strip <- Drawn_polys$Geom_type == "LINESTRING"
  Drawn_geom <- st_geometry(Drawn_polys)
  Drawn_geom[Strip] <- st_buffer(Drawn_geom[Strip], Strip_radius_m)
  Drawn_geom[Drawn_polys$Pin] <- st_buffer(Drawn_geom[Drawn_polys$Pin], Crown_radius_m)
  Drawn_geom[!Strip & !Drawn_polys$Pin] <- st_make_valid(Drawn_geom[!Strip & !Drawn_polys$Pin])
  st_geometry(Drawn_polys) <- Drawn_geom
  Drawn_lines <- filter(Shape_parts, Geom_type == "LINESTRING", Class %in% c("livefence", "remove fence"))
  New_fences <- filter(Drawn_lines, Class == "livefence") |> mutate(tree_shrub = case_when(Key == "lf - t" ~ "T", str_trim(Description) %in% c("T", "S", "F") ~ str_trim(Description), .default = NA_character_)) # the fence type, from the name (lf - t) or a description of just T, S or F
  New_pins <- filter(Shape_parts, Pin, !Crown)
  in_layer <- \(x, layer, polys) {
    x <- filter(x, map_lgl(Layers, \(l) layer %in% l))
    ## Shapes enter a layer only where it digitizes the ground under them: at least Layer_cover_share of a polygon's area on the layer's polygons, a line or pin touching one (ubc and past cover only some farms, and a shape beside or outside their edge must not start a new patch of map); shapes from the layer's own folder that fail are reported and skipped
    if (nrow(x)) {
      on_layer <- map_lgl(seq_len(nrow(x)), \(i) {
        g <- st_geometry(x)[i]
        if (!st_dimension(g) == 2) return(lengths(st_intersects(g, polys)) > 0)
        sum(as.numeric(st_area(st_intersection(st_union(st_make_valid(st_geometry(polys)[lengths(st_intersects(polys, g)) > 0])), g)))) >= Layer_cover_share * as.numeric(st_area(g))
      })
      own <- map_lgl(x$Folder, \(f) Folder_layers[[f]][1] == layer)
      if (any(own & !on_layer)) Skipped_log <<- c(Skipped_log, paste0("Skipped in ", layer, " (the layer does not digitize the ground under them): ", paste0("shape ", x$Shape_id[own & !on_layer], " (", x$Name[own & !on_layer], ", folder ", x$Folder[own & !on_layer], ")", collapse = ", ")))
      x <- x[on_layer, ]
    }
    x
  }
  Skipped_log <- character(0)
  Geometry_log <- pmap(Layer_prefixes, \(Layer, Poly, Line) {
    polys <- read_work(Prefix_files[[Poly]])
    lines <- read_work(Prefix_files[[Line]])
    dp <- in_layer(Drawn_polys, Layer, polys)
    dl <- in_layer(Drawn_lines, Layer, polys)
    nf <- in_layer(New_fences, Layer, polys)
    if (nrow(dp) + nrow(dl) == 0) return(tibble(Layer, Shapes = 0))
    p <- replace_polygons(polys, select(dp, lc_typ, trees_perc), Poly)
    l <- replace_lines(lines, dl, nf, dp, Line)
    bind_rows(write_checked(p, file.path(Src_dir, Prefix_files[[Poly]])), write_checked(l, file.path(Src_dir, Prefix_files[[Line]]))) |>
      mutate(Layer, Shapes = nrow(dp) + nrow(dl), .before = 1)
  }) |>
    list_rbind()
  ## Tree pins (one file for every period): pins under drawn polygons that edit middle (and so ubc too) are replaced; new pins from the middle folders added
  trees <- read_work(Prefix_files[["T"]]) |> mutate(Edited = FALSE)
  cover <- st_union(filter(Drawn_polys, !Ubc_only))
  Trees_under_ubc_only <- sum(lengths(st_intersects(trees, filter(Drawn_polys, Ubc_only))) > 0)
  trees <- trees[lengths(st_intersects(trees, cover)) == 0, ]
  new_trees <- trees[rep(1, nrow(New_pins)), ] |> mutate(id = NA, lc_id = next_ids(trees$lc_id, "T", nrow(New_pins)), Edited = TRUE)
  st_geometry(new_trees) <- st_geometry(New_pins)
  Geometry_log <- bind_rows(Geometry_log, write_checked(bind_rows(trees, new_trees), Trees_file) |> mutate(Layer = "all periods", Shapes = nrow(New_pins), .before = 1))
  print(Geometry_log)
  if (length(Skipped_log)) cat(Skipped_log, sep = "\n")
  cat("Tree pins left under polygons drawn in a ubc-only or past folder (the tree file is shared by all periods):", Trees_under_ubc_only, "\n")
}

# Record ----
## CHANGELOG entry, grouped by file
Entry <- c("", paste0("## ", Today, " — land-cover edits from Ch1-ssp-birds `Data/Landcover_edits/`"), "",
           if (nrow(Applied)) c("Attribute edits from `Attribute_edits.xlsx`:", "",
                                map_chr(split(Applied, Applied$File), \(a) paste0("- `", first(a$File), "`: ", paste(if_else(a$field == "remove", paste0("`", a$lc_id, "` removed (", a$note, ")"),
                                                                                                                       paste0("`", a$lc_id, "` `", a$field, "` ", a$Old_value, " → ", a$new_value, " (", a$note, ")")), collapse = "; "))), ""),
           if (Import_shapes) c(paste0("Shapes drawn in Google Earth Pro, `", basename(Shapes_kmz), "` (", nrow(Shapes), " shapes; folder 'middle' edits middle and ubc, 'ubc' edits ubc only, 'middle only' edits middle, 'Past' edits past; rules in Ch1-ssp-birds `Scripts/Landcover_edits.R`):"), "",
                                pmap_chr(filter(Geometry_log, !is.na(File)), \(Layer, Shapes, File, Before, After, Removed, New, Changed) paste0("- `", File, "` (", Layer, ", ", Shapes, " shapes): ", Before, " → ", After, " features; ", New, " new, ", Changed, " reshaped, ", Removed, " removed")),
                                if (length(Skipped_log)) paste0("- ", Skipped_log, "."),
                                "- Drawn polygons replace the polygons, live-fence stretches and tree points under them (new ids continue each prefix; region, imagery date and data year copied from the polygon they cover most); drawn lines replace the fences they trace."),
           "- All features not edited are unchanged (checked on re-reading).",
           paste0("- Copy of the folder before the edit: `../", basename(Backup_dir), "/`."))
write(Entry, Changelog, append = TRUE)
## Mark the applied rows in the workbook (openxlsx keeps the other sheets and formatting)
if (nrow(Edits)) {
  Wb <- openxlsx::loadWorkbook(Edits_xlsx)
  Status_col <- match("status", names(Edits_all))
  walk(Edits$Row, \(r) openxlsx::writeData(Wb, Edits_sheet, paste("applied", Today), startCol = Status_col, startRow = r))
  openxlsx::saveWorkbook(Wb, Edits_xlsx, overwrite = TRUE)
}
cat("Applied", nrow(Applied), "attribute edits", if (Import_shapes) paste("and", nrow(Shapes), "drawn shapes"), "; backup in", Backup_dir, "\n")
