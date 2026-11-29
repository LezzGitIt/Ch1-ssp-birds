## Multi-species wrangling for spOccupancy

# Load libraries ---------------------------------------------------
## Load libraries
library(tidyverse)
library(hms)
library(janitor)
library(chron)
library(readxl)
library(sf)
library(cowplot)
library(ebirdst)
library(mgcv)
ggplot2::theme_set(theme_cowplot())
# Pin functions that other attached packages mask (a plain assignment rather than conflicted, which turns every ambiguous call into an error)
select <- dplyr::select
filter <- dplyr::filter
match <- base::match

# Functions
source("/Users/aaronskinner/Library/CloudStorage/OneDrive-UBC/Academia/Rcookbook/Themes_funs.R")
source("Scripts/spOcc_fns.R")

# Load data ---------------------------------------------------------------
Wrangling_repo <- "../Ssp-bird-data-wrangling/"
External_path <- "../../../Datasets_external/"
Excels <- "Derived/Excels/"

## NOTE: Removing Hatico points until can digitize
Hatico_pc_nums <- str_pad(1:12, width = 2, pad = 0)

## Landscape metrics (Dist_forest, ssp, te) are built in the sibling Farm_diversity repo by 00a_Extract_lcs.R and 00b_LSM.R
Lsm <- read_lsm()

Site_covs <- read_csv(paste0(Wrangling_repo, Excels, "Site_covs.csv"))
Event_covs <- read_csv(paste0(Wrangling_repo, Excels, "Event_covs.csv")) %>%
  filter(!Id_survey_no_dc %in% paste0("MB-VC-EH_", Hatico_pc_nums)) %>%
  left_join(Lsm, by = c("Id_survey", "Year"))

load(paste0(Wrangling_repo, "Rdata/NE_layers_Colombia.Rdata"))

# >Subset -----------------------------------------------------------------
Subset_tbl <- expand_grid(
  Pc_Habitat = c("Forest", "Gradient", "All"),
  Spp_subset = c("Forest", "All", "Nonforest"),
  Habitat_split = c(TRUE, FALSE) 
  #Cipav = c(TRUE, FALSE)
) %>%
  mutate(
    Subset_i = row_number(),
    # The 'Order_' vectors are defined in the '>Ordering' section
    Spp_order = case_when(
      Pc_Habitat == "Gradient" & Spp_subset == "Forest" ~ "Order_meta_forest",
      Pc_Habitat == "Gradient" & Spp_subset == "All" ~ "Order_meta",
      Pc_Habitat == "Gradient" & Spp_subset == "Nonforest" ~ "Order_meta_no_forest",
      Pc_Habitat == "Forest" ~ "Order_forest2",
      .default = "Order_spp"
    )
    # Reorder columns
  ) %>% select(Subset_i, everything())
Subset_tbl #%>% view()

i <- 10 # 3, 9, 10, 15
Subset_cfg <- Subset_tbl %>%
  #filter(Pc_Habitat == "Gradient" & Spp_subset == "All" & Habitat_split == FALSE) #%>% 
  slice(i)

Pc_Habitat_i <- Subset_cfg %>% pull(Pc_Habitat)
Spp_subset_i <- Subset_cfg %>% pull(Spp_subset)
Habitat_split_i <- Subset_cfg %>% pull(Habitat_split)
Spp_order_i <- Subset_cfg %>% pull(Spp_order)
Subset_cfg

## Coordinate jitter for the spatial model: rows at the same physical location (stacked seasons / year-groups, and the same point under several collector IDs) need distinct coordinates. Use ±1 mm with a fixed seed (2026-10-30 backtrack fits): ±1 cm and ±2 m mixed badly (loadings ESS ~37-71 vs ~230-330, intercept / Tot_prec Rhats up to > 2), while ±1 mm gave good Rhats; but in the ±1 mm fits the spatial effects at locations with stacked rows barely move (posterior SD ~0.03-0.05 vs ~0.36 in the grid.index fit, ESS ~3), so their apparent convergence may be an artefact (to check with Doser). The multi-season and grid.index models avoid jitter altogether. Most ±1 mm draws put some pair of rows < 0.1 mm apart, which crashes the fit with "dpotrf var failed" (near-singular nearest-neighbour correlation matrices), so the seed is one whose draw keeps the closest pair at 0.123 mm (the only one of seeds 20261029-48 at >= 0.1 mm). Covariates are extracted at the true coordinates; only msOcc_l$coords is jittered
## Jitter only when the list feeds the stacked spatial model (TRUE); the multi-season model averages each location's coordinates over its rows, so it needs none (FALSE: true coordinates, no separation check)
Coords_jitter <- FALSE
Coords_jitter_m <- 0.001
# Minimum distance allowed between any two jittered rows; the jittering step stops if the draw puts a pair closer than this (closest pair 0.1 mm ran fine, 0.02-0.03 mm crashed)
Coords_min_sep_m <- 1e-4
Coords_seed <- 20261042

## Subset Event_covs, which subsets the other datasets
# REMOVE HABITAT IN LEFT_JOIN AND FILTER
if(Pc_Habitat_i == "Forest"){
  Event_covs <- Event_covs %>% 
    left_join(Site_covs[,c("Id_survey_no_dc", "Habitat")]) %>% 
    filter(Habitat == "Bosque") %>%  
    select(-Habitat)
} else if(Pc_Habitat_i == "Gradient"){
  Site_covs_join <- Site_covs %>% 
    select("Id_survey_no_dc", "Ecoregion", "Farm_name", "Habitat")
  Event_covs <- Event_covs %>% 
    left_join(Site_covs_join) %>% 
    filter(Ecoregion == "Piedemonte")
  #filter(Pc_start < as_hms("12:00:00"))
} else if(Pc_Habitat_i == "All"){
  Event_covs 
}

Mosaic <- FALSE
if(!Mosaic){
  # Cultivos is recoded to Mosaic further down (Site covariates), so drop it here as well
  Event_covs <- Event_covs %>%
    filter(!Habitat %in% c("Mosaic", "Cultivos"))
}

Cipav_i <- FALSE
if(!Cipav_i){
  Event_covs <- Event_covs %>% filter(Institution_name != "Cipav")
}

# Use semi_join to subset relevant point counts
Site_covs <- Site_covs %>% semi_join(Event_covs)
Bird_pcs_analysis <- read_csv(
  paste0(Wrangling_repo, Excels, "Bird_pcs/Bird_pcs_analysis.csv")
) %>% filter(!Id_survey_no_dc %in% paste0("MB-VC-EH_", Hatico_pc_nums)) %>%
  semi_join(Event_covs)
Pc_locs_dc_sf <- st_read(
  paste0(Wrangling_repo, "Derived/Geospatial/shp/Pc_locs_dc.gpkg")
) %>% filter(!Id_survey_no_dc %in% paste0("MB-VC-EH_", Hatico_pc_nums)) %>% 
  semi_join(Site_covs) #%>% 
#filter(Institution_name != "Cipav" & Ecoregion == "Piedemonte")
Ft <- read_csv(paste0(Wrangling_repo, Excels, "Traits/Functional_traits.csv"))

# Breeding records matrix from Moreno-palacios
Breed_records <- read_csv(
  paste0(External_path, "Palacios_breeding_database.csv")
) %>%
  mutate(across(where(is.character), as.factor),
         date = paste(year, month, day, sep = "-"),
         date = as.Date(date, format = "%Y-%m-%d"),
         doy = yday(date))

# Row identifier ----------------------------------------------------------
Event_covs %>% 
  select(Id_survey, Year_grp, N_samp_periods, Season, 
         contains("rep", ignore.case = TRUE)) 

#NOTE:: The unique row identifier  [e.g. ID x Year] is critical , this defines what a row is in your dataframes and how many rows each dataframe will have 
Row_identifier <- c("Id_survey", "Year_grp", "Season") #, "Season"

# NOTE:: This is a REMINDER, need to replace all 'Rep ano grp' with 'Rep season' and viceaversa depending on whether "Season" is included in the Row_identifier
Rep_identifier <- "Season" # Year_grp
paste0("Rep_", Rep_identifier)

# Final formatting --------------------------------------------------------
Bird_pcs_analysis2 <- Bird_pcs_analysis %>%
  mutate(Species_ayerbe_ = str_replace_all(Species_ayerbe, " ", "_"))

## Add Rep_season to tbl 
# Pc_start & Rep_season are equivalent in terms of grouping (when combined with Id_survey & Year_grp), but since we are using Rep_season for formatting of analysis dataframes it makes sense to include Rep_season as well
date_join_spp_obs <- Event_covs %>% 
  select(Id_survey, Year_grp, Season, Date, Pc_start, Rep_season)
Bird_pcs_analysis3 <- Bird_pcs_analysis2 %>% 
  left_join(date_join_spp_obs)

# Species selection and ordering ----------------------------------------------
## Join with functional traits 
Ft_abu <- Bird_pcs_analysis3 %>% 
  count(Species_ayerbe, sort = T) %>% 
  left_join(Ft)

## Set minimum number of point-count visits with a detection (rows of Bird_pcs_analysis, one per species x visit), which in turn sets the number of species
Num_detect_cutoff <- 1 # Gradient, all species (i = 10), 2026-10-23 data: 5 = 162, 13 = 111, 17 = 102, 18 = 101, 19 = 99, 20 = 97 species
Ft_abu2 <- Ft_abu %>% mutate(In_out = if_else(n >= Num_detect_cutoff, "In", "Out"))
Ft_abu3 <- Ft_abu2 %>% filter(In_out == "In")

if(Spp_subset_i == "Forest"){
  Ft_abu3 <- Ft_abu3 %>% 
    filter(Habitat %in% c("Forest", "Woodland", "Riverine")) # "Riverine"
  # Subset non-forest species (81)
} else if(Spp_subset_i == "All"){
  Ft_abu3
} else if(Spp_subset_i == "Nonforest"){
  Ft_abu3 <- Ft_abu3 %>% 
    filter(!Habitat %in% c("Forest", "Woodland", "Riverine"))
}
Ft_abu3 %>% pull(Species_ayerbe) %>% unique()
nrow(Ft_abu3)

In_out_compare_plot <- function(var){
  Ft_abu2 %>% 
    count(In_out, {{ var }}) %>% 
    group_by(In_out) %>% 
    mutate(label = scales::percent(n / sum(n))) %>% 
    ggplot(aes(x = In_out, y = n, fill = {{ var }})) +
    geom_bar(stat = "identity", position = "fill") +
    geom_text(aes(label = label),
              position = position_fill(vjust = 0.5),
              color = "white") +
    scale_y_continuous(labels = scales::percent) +
    labs(x = NULL, y = NULL)
}
In_out_compare_plot(Trophic.Niche)
In_out_compare_plot(Trophic.Level)
In_out_compare_plot(Forest_bin)
In_out_compare_plot(Migration_avo)
In_out_compare_plot(Habitat.Density)

Ft_abu %>% anti_join(Ft_abu2) %>% 
  tabyl(Trophic.Niche) #Trophic.Level
#pull(Species_ayerbe)
Ft_abu2 %>% #tabyl(Trophic.Level)
  tabyl(Trophic.Niche)
#pull(Species_ayerbe)

# Remove species under the minimum number of distinct point counts 
Bird_pcs_analysis4 <- Bird_pcs_analysis3 %>% 
  filter(Species_ayerbe %in% Ft_abu3$Species_ayerbe)

# >Ordering -----------------------------------------------------------------
# From spOccupancy vignette: 'Place a common species first. The first species has all of its factor loadings set to fixed values, and so it can have a large influence on the resulting interpretation on the factor loadings and latent factors... For the remaining 𝑞−1 factors, place species that you believe will show different occurrence patterns than the first species'

## We want to find a few distinct species to place at the top of the species x site matrix. We will examine body size, habitat associations, trophic levels, and range size to select a diversity of species 
Ft_abu4 <- Ft_abu3 %>% select(
  Species_ayerbe, n, Mass, contains(c("Habitat", "Trophic")), Range.Size
) %>% arrange(desc(n))

# Habitat association - Forest, Shrubland, Wetland, grassland, human modified 
Ft_abu4 %>% arrange(Habitat) %>% 
  select(Species_ayerbe, Habitat) #%>% view()
Ft_abu4 %>% count(Habitat, sort = T) %>% 
  filter(n > 1)

# Trophic levels - c("Carnivore", "Herbivore", "Omnivore") # Granivore, Nectarivore
Ft_abu4 %>% count(Trophic.Level, sort = T) 
Ft_abu4 %>% count(Trophic.Niche, sort = T) 

# Visualize body size
Ft_abu4 %>% ggplot() + 
  geom_histogram(aes(x = Mass))

## Select species order
Order_spp <- c("Tyrannus_melancholicus", "Synallaxis_azarae", "Milvago_chimachima", "Thraupis_episcopus", "Camptostoma_obsoletum", "Troglodytes_aedon", "Pitangus_sulphuratus", "Bubulcus_ibis") # Other options could include "Milvago_chimachima", "Pteroglossus_castanotis", Ortalis_garrula, Manacus_manacus, Todirostrum_cinereum,  Columbina_talpacoti, Pitangus_sulphuratus
Order_meta <- c("Tyrannus_melancholicus", "Manacus_manacus", "Milvago_chimachima", "Pitangus_sulphuratus", "Crotophaga_ani", "Troglodytes_aedon", "Camptostoma_obsoletum", "Columbina_talpacoti", "Volatinia_jacarina")
Order_meta_no_forest <- c("Tyrannus_melancholicus", "Milvago_chimachima", "Pitangus_sulphuratus", "Crotophaga_ani", "Troglodytes_aedon", "Camptostoma_obsoletum", "Columbina_talpacoti", "Volatinia_jacarina")
Order_meta_forest <- c("Rupornis_magnirostris", "Crotophaga_major", "Thraupis_palmarum", "Mesembrinibis_cayennensis", "Dendrocincla_fuliginosa", "Gymnomystax_mexicanus", "Patagioenas_cayennensis", "Pteroglossus_castanotis", "Amazona_ochrocephala") # "Cercomacroides_tyrannina", Manacus_manacus"
Order_forest <- c("Tyrannus_melancholicus", "Synallaxis_azarae", "Ortalis_garrula", "Rupornis_magnirostris", "Piaya_cayana", "Icterus_nigrogularis", "Pitangus_sulphuratus") # Consider adding "Coragyps_atratus", "Sicalis_flaveola", "Leptotila_verreauxi", "Psarocolius_decumanus", "Ortalis_garrula", "Turdus_fuscater"
Order_forest2 <- c("Synallaxis_azarae", "Turdus_fuscater", "Rupornis_magnirostris", "Myioborus_miniatus", "Psarocolius_decumanus", "Piaya_cayana", "Patagioenas_fasciata", "Thraupis_palmarum", "Colibri_thalassinus")

# Ensure names are spelled correctly and in the analysis tbl
Order_meta_no_forest %in% Bird_pcs_analysis4$Species_ayerbe_

# Site covariates ---------------------------------------------------------
## Covariates that are fixed for a given point count x Year_grp combination
date_join_year <- Event_covs %>% 
  distinct(Id_survey_no_dc, across(all_of(Row_identifier)), Year, Uniq_db, Canopy_cover, Canopy_height_m, ssp, te, Dist_forest)
## Time covariate: mean survey date of each location x period in decimal years (occupancy covariates must be constant within a location-period), replacing the year-group's first year (Year1), which put e.g. the locations surveyed only in Nov-Dec 2017 at 2016
Survey_dates <- survey_dates(Event_covs, by = Row_identifier)

Site_covs2 <- Site_covs %>%
  full_join(date_join_year) %>%
  # Change these two points to "Mosaic". This allows them to be included without biasing any of the landcovers we care more about (ssp, forest)
  mutate(
    Habitat = if_else(Habitat == "Cultivos", "Mosaic", Habitat)
  ) %>% 
  # Some GAICA points were sampled 2x in a single Year_grp across different years. Take the measurement from 2016.
  slice_max(by = all_of(Row_identifier), order_by = Year) %>%
  arrange(across(all_of(Row_identifier))) %>%
  # Otún Quimbaya (Risaralda) has no SCR property polygon, so give its points their own Id_scr
  mutate(Id_scr = ifelse(str_detect(Id_survey_no_dc, "^MB-R-OQ_"), "Oq_farm_id", Id_scr)) %>%
  left_join(Survey_dates, by = Row_identifier, relationship = "one-to-one") %>%
  mutate(
    across(where(is.character), as.factor),
    Ecoregion = relevel(Ecoregion, ref = "Piedemonte")
  ) %>%
  select(all_of(Row_identifier), Survey_date, Id_survey_no_dc, Farm_name, Id_scr, Uniq_db, Department, Ecoregion, Elev, Tot_prec, Habitat, Habitat_sub, Uniq_db, Canopy_cover, Canopy_height_m, ssp, te, Dist_forest)

if(Habitat_split_i){
  Site_covs2 <- Site_covs2 %>% 
    mutate(Habitat = case_when(
      Habitat_sub == "Ripario" ~ "Bosque ripario",
      Habitat == "Ssp" ~ paste0(Habitat, "-", Habitat_sub), 
      .default = Habitat
    )) %>% mutate(Habitat = case_when(
      Habitat == "Ssp-Intensivo" ~ "Ssp-Arboles dispersos",
      Habitat %in% c("Ssp-Banco de forraje", "Ssp-Setos") ~ "Ssp-Setos forrajeros",
      .default = Habitat
    )) 
}
# Remove Habitat_sub 
Site_covs3 <- Site_covs2 %>% select(-Habitat_sub) 

if(Pc_Habitat_i %in% c("Gradient", "All")){
  Site_covs3 <- Site_covs3 %>% 
    mutate(Habitat = fct_relevel(Habitat, c("Pastizales", "Mosaic", "Ssp", "Bosque"))) #"Bosque ripario")
}

## Farm groupings for the occupancy random effects, keyed on department + farm name because farm names repeat across departments (e.g. La pradera, La esperanza)
# One farm that the data collectors recorded as two (used in every run)
Farm_same <- c("Meta_La pradera 1" = "Meta_La pradera", "Meta_La pradera 2" = "Meta_La pradera")
# Alternative grouping (Farm_join_num): neighbouring farms with the same landscape context joined into one unit, based on site knowledge; every other farm stays its own unit
Farm_join <- c(
  "Meta_Las palmas" = "Meta_Las palmas + Corinto + El amparo", "Meta_Corinto" = "Meta_Las palmas + Corinto + El amparo", "Meta_El amparo" = "Meta_Las palmas + Corinto + El amparo",
  "Meta_La candelaria" = "Meta_La candelaria + Las pavas", "Meta_Las pavas" = "Meta_La candelaria + Las pavas",
  "Meta_La rosania 1" = "Meta_La rosania 1 + El porvenir 1 + La cristalina", "Meta_El porvenir 1" = "Meta_La rosania 1 + El porvenir 1 + La cristalina", "Meta_La cristalina" = "Meta_La rosania 1 + El porvenir 1 + La cristalina",
  "Meta_Los cambulos 2" = "Meta_Los cambulos 2 + La esmeralda", "Meta_La esmeralda" = "Meta_Los cambulos 2 + La esmeralda"
)

# Mean and SD that scale() uses below, saved with the data list so plots can show covariates in their original units
Scaling_occ <- Site_covs3 %>%
  select(where(is.numeric)) %>%
  pivot_longer(everything(), names_to = "Covariate", values_to = "Value") %>%
  summarise(Mean = mean(Value, na.rm = TRUE), SD = sd(Value, na.rm = TRUE), .by = Covariate) %>%
  mutate(Process = "occupancy")

# Scale numeric values, create numeric random effects
Site_covs4 <- Site_covs3 %>%
  mutate(Farm_key = paste(Department, Farm_name, sep = "_"),
         Farm_key = coalesce(unname(Farm_same[Farm_key]), Farm_key)) %>%
  mutate(across(where(is.numeric), ~ as.numeric(scale(.))),
         # Categorical random effects have to be specified as numeric in spOccupancy
         Farm_num = as.numeric(factor(Farm_key)),
         Farm_join_num = as.numeric(factor(coalesce(unname(Farm_join[Farm_key]), Farm_key))),
         # Point-count location, collector-free, so a point surveyed by several collectors or in several years is one level
         Id_survey_no_dc = as.numeric(Id_survey_no_dc),
         Id_scr = as.numeric(Id_scr)) %>%
  select(-Farm_key)

if(Pc_Habitat_i %in% c("Forest", "All")) {
  Site_covs4 <- Site_covs4 %>% 
    mutate(
      Ecoregion_num = as.numeric(Ecoregion),
      Department_num = as.numeric(Department)
    )
}

# >Rm habitat = cultivos?  -------------------------------------------------
# There are two points with Habitat == "Cultivos". These can be removed or can be changed to "Mosaic". Here I change them to "Mosaic", which allows them to be included without biasing any of the landcovers we care more about (ssp, forest)

# Adjust Row_identifier
#if(any(str_detect(Row_identifier, "Year_grp"))){
#  Row_identifier <- str_replace_all(Row_identifier, "_grp", "1")
#}

#Rm_tbl <- Site_covs2 %>% filter(is.na(Habitat)) %>% 
#distinct(across(all_of(Row_identifier)))

# Observation covariates ----------------------------------------------------
## Create and format key detection covariates

# >Breeding probability ---------------------------------------------------
# Moreno-palacios original model had guild , but remove here given that spOccupancy can't incorporate species level covariates
# To try - consider Ecoregion to region mapping; scale within each region instead of between regions; interaction between habitat type * breed_prob

if(FALSE){ # Slow
  GAM_region <- gam(
    breedingCor ~ s(doy, by=region, bs="cc", k=-1) + s(year, bs="re") + Elevation + latitude, # + guild
    family = "binomial", 
    data = Breed_records[Breed_records$status =="Native",], 
    method = "REML")
  saveRDS(GAM_region, file = "Derived/Rdata/Palacios_GAM_region.rds")
}
GAM_region <- readRDS("Derived/Rdata/Palacios_GAM_region.rds")

# Isolate the unique sites X julian day combinations along with relevant covariates
Sampled_sites <- Event_covs %>% 
  left_join(Site_covs) %>%
  distinct(Ecoregion, Julian_day, Elev, Lat)
# Rename to match with Moreno-Palacios model
newdat_sites <- Sampled_sites %>% 
  rename(doy = Julian_day,
         Elevation = Elev, 
         latitude = Lat) %>% 
  # Hold year at the mean 
  mutate(year = round(mean(Breed_records$year, na.rm = TRUE), 0))

# Generate table of equivalent names between SCR ecoregions and Moreno-palacios regions
Ecoregion_equiv <- tibble(
  Ecoregion = c("Bajo magdalena", "Boyaca santander", "Cafetera", "Rio cesar", "Piedemonte"), 
  region = c("Caribbean", "Andes", "Andes", "Caribbean", "Orinoquia")
)
if(Pc_Habitat_i == "Gradient"){
  Ecoregion_equiv <- Ecoregion_equiv %>% filter(Ecoregion == "Piedemonte")
}
newdat_sites2 <- newdat_sites %>% left_join(Ecoregion_equiv)

## Predict the Probability of breeding using Moreno-Palacios model
# The response here (Prob_breed) represents probability an individual (or observation) shows breeding activity on that day
Prob_breed_tbl <- newdat_sites2 %>% 
  mutate(Prob_breed = predict(GAM_region, newdat_sites2, type = "response"),
         Prob_breed = as.numeric(Prob_breed)) %>%
  # Change names back so that they match with Event_covs
  rename(Julian_day = doy, Elev = Elevation, Lat = latitude) %>%
  select(-c(year, region))

# Join to Event_covs
Event_covs2 <- Site_covs %>% 
  select(Id_survey_no_dc, Elev, Lat) %>%
  right_join(Event_covs) %>%
  left_join(Prob_breed_tbl) %>% 
  select(-c(Elev, Lat))

# >Binary forest ----------------------------------------------------------
# Create binary forest column for detection covariate
Site_covs_forest <- Site_covs %>% 
  mutate(Forest_bin = ifelse(Habitat == "Bosque", "Y", "N"))
Event_covs3 <- Event_covs2 %>% 
  left_join(Site_covs_forest[,c("Id_survey_no_dc", "Forest_bin")]) #%>%
#mutate(Julian_day2 = poly(Julian_day, 2),
#      Pc_start2 = poly(Pc_start, 2))

# >Registered_by ---------------------------------------------------------
Event_covs4 <- Event_covs3 %>% 
  mutate(
    Registered_by = ifelse(
      Uniq_db == "Ubc mbd" & Year_grp == "22",  
      "Aaron Alexander Skinner, Santiago Lugo-Enciso", 
      Registered_by
    ))
Collector_team_join <- Event_covs4 %>% 
  distinct(Uniq_db, Year_grp, Registered_by) %>% 
  mutate(Team = row_number(), .by = Uniq_db) %>% 
  # For now I just assign the NAs to a 3rd Collector_team. These will have little data so will hopefully get partially pooled towards the average. 
  # TO DO - Consider random sampling of categorical variable instead of assigning to "Unk"
  mutate(Collector_team = paste0(Uniq_db, Team), 
         Collector_team = ifelse(is.na(Registered_by), "Unk", Collector_team),
         Collector_team_num = row_number()) %>%
  select(-Team) %>% 
  mutate(Collector_team_num = first(Collector_team_num), .by = Collector_team)

Event_covs5 <- Event_covs4 %>% 
  left_join(Collector_team_join) %>%
  mutate(Collector_team_num = as.factor(Collector_team_num)) #, 
#Collector_team = as.numeric(Collector_team))
#sample(unique(Event_covs5$Collector_team), size = 20)
Event_covs5 %>% distinct(Uniq_db, Collector_team_num)

# >Format ------------------------------------------------------------------
# Generate Obs_covs_df where each row is a unique ID [Id_survey, Year_grp], each column is a site visit, and the 'Variable' column identifies which Observation covariate the row corresponds to  
# Final touches, scale
Event_covs6 <- Event_covs5 %>%
  mutate(Rep_season = as.factor(Rep_season), 
         Sampling_day_log = log(Sampling_day))

# Mean and SD that scale() uses below (times of day in seconds), saved with the data list
Scaling_det <- Event_covs6 %>%
  select(where(~ is.numeric(.) | inherits(., "hms"))) %>%
  mutate(across(everything(), as.numeric)) %>%
  pivot_longer(everything(), names_to = "Covariate", values_to = "Value") %>%
  summarise(Mean = mean(Value, na.rm = TRUE), SD = sd(Value, na.rm = TRUE), .by = Covariate) %>%
  mutate(Process = "detection")

# Lengthen then widen dataframe
Obs_covs_df <- Event_covs6 %>%
  mutate(across(where(~ is.numeric(.) | inherits(., "hms")), ~ scale(.)),
         across(everything(), as.character)) %>%
  pivot_longer(
    # Select detection covariates here
    cols = c(
      Collector_team_num, Julian_day, Prob_breed, Pc_start, Pc_duration, Sampling_day_log, Forest_bin #Julian_day2, Pc_start2
    ),      
    names_to = "Variable",          
    values_to = "Value"             
  ) %>%
  arrange(across(all_of(Row_identifier[-1])), Rep_season) %>%
  pivot_wider(
    id_cols = c(all_of(Row_identifier), Variable),
    names_from = c(Rep_season),
    names_glue = "Rep_season{Rep_season}",
    values_from = c(Value)
  ) 

# Split Obs_covs_df into a list, where each slot in the list is a covariate 
Obs_covs_grp <- Obs_covs_df %>%
  arrange(across(all_of(Row_identifier))) %>%
  group_by(Variable) 
Obs_covs_l <- Obs_covs_grp %>% group_split(.keep = FALSE)
keys <- Obs_covs_grp %>% 
  group_keys() %>% 
  pull(Variable)
names(Obs_covs_l) <- keys

# Define functions to convert type back to original type (date , time, character, etc.)
Type_tbl <- Event_covs6 %>% 
  select(names(Obs_covs_l)) %>% 
  map_dfr(., class) %>% 
  filter(Pc_start == "hms") %>%
  pivot_longer(everything(), names_to = "Variable", values_to = "Type") %>% 
  mutate(Type = ifelse(Type == "hms", "numeric", Type)) %>%
  arrange(Variable)
Type_vec <- Type_tbl %>% pull(Type)
convert_type_chr <- paste("as", Type_vec, sep = ".")
convert_type <- map(convert_type_chr, rlang::as_function)

# Apply convert_type to variables in list
Obs_covs_l2 <- map2(Obs_covs_l, convert_type, \(Obs_covs, type) {
  # Apply transformations on the first 3 elements
  Obs_covs %>% mutate(across(-all_of(Row_identifier), ~ type(.))) %>% 
    select(-all_of(Row_identifier))
})

# Change Collector_team from factor to numeric via its labels: each replicate column is its own factor (levels = only the teams present in that column, sorted as text), so as.numeric() alone returns level positions that differ between columns
Obs_covs_l2$Collector_team_num <- map_dfr(Obs_covs_l2$Collector_team_num, \(x) as.numeric(as.character(x)))

# Abundance formatting ----------------------------------------------------
## Join abundance data (just containing points where species was observed) with all the point counts that the species could have been observed at.

# Event_covs contains all points surveyed (including Spp_obs == 0)
date_join_rep <- Event_covs %>% 
  distinct(across(all_of(Row_identifier)), Rep_season)

# NOTE:: The right_join effectively adds NAs for Count where species could have been observed but weren't (lengthening the dataframe)
Abund_no_obs <- Bird_pcs_analysis4 %>%
  select(all_of(Row_identifier), Rep_season, Species_ayerbe_, Count) %>% 
  right_join(date_join_rep) %>% 
  # Change NAs to 0s
  mutate(Count = if_else(is.na(Count), 0, Count))

# NOTE:: There are only 56 point counts where Spp_obs == 0, but there are another 100+ points where all the species observed were >50m and thus were removed from the abundance data. 
Event_covs %>% filter(Spp_obs == 0)
Abund_no_obs %>% filter(is.na(Species_ayerbe_))

Abund_no_obs2 <- Abund_no_obs %>%
  summarize(
    Count = sum(Count),
    .by = c(Species_ayerbe_, all_of(Row_identifier), Rep_season)
  )

Abund_wide_l <- Abund_no_obs2 %>% 
  unite(Row_id, all_of(Row_identifier), sep = ".", remove = FALSE) %>%
  arrange(across(all_of(Row_identifier))) %>%
  select(-all_of(Row_identifier)) %>%
  pivot_wider(
    names_from = Row_id,
    values_from = Count,
    values_fill = 0
  ) %>%
  split(.$Rep_season)

# Generate a species list so that each replicate tbl (1-5) will have the full species list
Species_list <- Bird_pcs_analysis4 %>% distinct(Species_ayerbe_)

reorder.species <- function(Order_vec){
  Species_list %>% 
    arrange(match(Species_ayerbe_, {{ Order_vec }})) %>% 
    pull(Species_ayerbe_)
}

# Reorder species for more efficient estimation of latent factors
Spp_order <- reorder.species(!!sym(Spp_order_i))

# Join with Species_list and convert NAs to 0s
Abund_rep_l <- map(Abund_wide_l, \(rep_df){
  df <- rep_df %>%
    select(-Rep_season) %>%
    right_join(Species_list) %>% 
    arrange(match(Species_ayerbe_, Spp_order)) %>% 
    mutate(across(everything(), ~replace_na(.x, 0))) %>%
    column_to_rownames(var = "Species_ayerbe_")
})

# Any of the observation covs (start time, pc length, or date) dataframes have NAs where a given point count wasn't surveyed at a given repetition. Use this data frame to assign NAs to the abundance dataframe
ncols_det <- ncol(Obs_covs_l$Pc_start)
start_det_cols <- length(Row_identifier) + 1

TF_mat <- !is.na(Obs_covs_l$Pc_start[,start_det_cols:ncols_det])  #659 rows
str(Obs_covs_l$Pc_start)

### Check from postiron
spp <- c("Glaucis_hirsutus", "Ardea_alba", "Eudocimus_ruber")

# Check alignment between detection covs (rows = sites) and abundance columns (sites)
det_rows <- Obs_covs_l$Pc_start %>%
  unite(Row_id, all_of(Row_identifier), sep = ".") %>%
  pull(Row_id)
abu_cols <- colnames(Abund_rep_l[[1]])
stopifnot(identical(det_rows, abu_cols))

# Compare counts before/after masking
diag_tbl <- map_dfr(seq_along(Abund_rep_l), \(i){
  tbl <- Abund_rep_l[[i]]
  keep <- TF_mat[, i]
  tibble(
    rep = i,
    species = spp,
    nonzero_pre = sapply(spp, \(s) sum(tbl[s, ], na.rm = TRUE)),
    nonzero_kept = sapply(spp, \(s) sum(tbl[s, keep], na.rm = TRUE)),
    nonzero_masked = sapply(spp, \(s) sum(tbl[s, !keep], na.rm = TRUE))
  )
})
diag_tbl
## Remove

Abund_nas <- map(seq_along(Abund_rep_l), \(replicate){
  
  mat <- as.matrix(Abund_rep_l[[replicate]])   # species × sites
  keep <- TF_mat[, replicate]     # length = sites
  
  mat[, !keep] <- NA
  mat
})
Abund_array <- simplify2array(Abund_nas)
dim(Abund_array)

if(FALSE){
  # Turn list (each slot is a replicate) into an array (each matrix slice is a replicate)
  Abund_nas_ul <- unlist(Abund_nas)
  
  # Ordering of unlist -> array requires filling the array by species, sites, and then replicates
  sppXsite <- dim(Abund_rep_l[[1]])
  n_replicates <- length(Abund_rep_l)
  
  Abund_array <- array(Abund_nas_ul, dim = c(sppXsite[1], sppXsite[2], n_replicates))
  rownames(Abund_array) <- rownames(Abund_rep_l$`1`)
}

# Understand Abundance array 
dim(Abund_array)
Abund_array[1,,1] # First species, all sites, first replicate
Abund_array[,1,1] # All species, first site, first replicate
Abund_array[,1,2] # Second replicate is all NAs because CIPAV only surveyed once

# Coordinates -------------------------------------------------------------

add_year_join <- Site_covs2 %>% distinct(across(all_of(Row_identifier)))

# Arrange coordinates 
Coords_arr <- Pc_locs_dc_sf %>% 
  distinct(Id_survey, geom) %>% 
  # Add year 
  left_join(add_year_join) %>%
  #anti_join(Rm_tbl) %>%
  arrange(across(all_of(Row_identifier)))
# Project coordinates for Colombia (metres), then, if Coords_jitter, jitter by up to Coords_jitter_m (see the configuration at the top) with a fixed seed so the list rebuilds identically
set.seed(Coords_seed)
Coords <- Coords_arr %>%
  st_transform(crs = st_crs("EPSG:32618")) %>%
  { if (Coords_jitter) st_jitter(., amount = Coords_jitter_m) else . } %>%
  st_coordinates()
if (Coords_jitter) {
  Coords_closest_m <- min(dist(Coords))
  if (Coords_closest_m < Coords_min_sep_m) stop("Closest pair of jittered rows is ", signif(Coords_closest_m * 1000, 2), " mm apart (< Coords_min_sep_m); change Coords_seed or Coords_jitter_m")
}

# Biogeographic clipping --------------------------------------------------
## Idea from Socolar's (2022) paper: Biogeographic multi-species occupancy models for large-scale survey data. We only want to include point count locations that are within the species range (+ some buffer), differentiating a true zero (possible but not observed) vs points that are simply out of range (more like an NA).

# Create species list of those that have maps
No_maps <- c("Leptotila verreauxi", "Accipiter bicolor", "Thripadectes virgaticeps")
Species_list2 <- Species_list %>% 
  mutate(Species_ayerbe = str_replace(Species_ayerbe_, "_", " ")) 
Species_list_maps <- Species_list2 %>% 
  filter(!Species_ayerbe %in% No_maps) %>%
  pull(Species_ayerbe)

# Load in relevant shapefiles
safe_st_read <- safely(st_read)
Ayerbe_mod_spp_l <- map(Species_list2$Species_ayerbe, \(spp){
  safe_st_read(dsn = "../Geospatial_data/Ayerbe_shapefiles_1890spp", layer = spp)
})
Ayerbe_mod_spp_l2 <- map(Ayerbe_mod_spp_l, "result")
names(Ayerbe_mod_spp_l2) <- Species_list2$Species_ayerbe

# >Species-specific replacements ------------------------------------------
# Use ebird or BirdLife maps when they don't exist in the Ayerbe shapefiles
# NOTE that Leptotila verreauxi is NULL because it is not in the Ayerbe shapefiles
if("Leptotila verreauxi" %in% Species_list2$Species_ayerbe){
  #whtdov_path <- ebirdst_download_status(
  #species = "Leptotila verreauxi", download_ranges = TRUE, pattern = "range_raw_9km"
  #) 
  whtdov_range <- load_ranges("whtdov", resolution = "9km", smoothed = F) %>% 
    select(scientific_name, geom) %>% 
    rename(Nombre = scientific_name, 
           geometry = geom)
  # Crop to just Colombia (Not really necessary)
  whtdov_range_col <- st_crop(whtdov_range, neCol)
  Ayerbe_mod_spp_l2$`Leptotila verreauxi` <- whtdov_range_col
}
if("Accipiter bicolor" %in% Species_list2$Species_ayerbe){
  bichaw1_range <- load_ranges("bichaw1", resolution = "9km", smoothed = F) %>% 
    select(scientific_name, geom) %>% 
    rename(Nombre = scientific_name, 
           geometry = geom)
  bichaw1_range_col <- st_crop(bichaw1_range, neCol)
  Ayerbe_mod_spp_l2$`Accipiter bicolor` <- bichaw1_range_col
}
# Thripadectes_virgaticeps range map from BirdLife International
if("Thripadectes virgaticeps" %in% Species_list2$Species_ayerbe){
  Thripadectes_virgaticeps_sf <- st_read(
    "../Geospatial_data/Thripadectes_virgaticeps", 
    layer = "SppDataRequest"
  ) %>% 
    rename(Nombre = SCI_NAME) %>% 
    select(Nombre, geometry)
  Thripadectes_virgaticeps_sf_col <- st_crop(Thripadectes_virgaticeps_sf, neCol)
  Ayerbe_mod_spp_l2$`Thripadectes virgaticeps` <- Thripadectes_virgaticeps_sf_col 
}
if("Machaeropterus striolatus" %in% Species_list2$Species_ayerbe){
  Ayerbe_mod_spp_l2$`Machaeropterus striolatus` <- st_read(
    dsn = "../Geospatial_data/Ayerbe_shapefiles_1890spp", 
    layer = "Machaeropterus regulus"
  )
}

# Bind into single spatial object
Ayerbe_mod_spp <- do.call(rbind, Ayerbe_mod_spp_l2) %>% st_make_valid()

## Calculate the shortest distance (km) from each point count location to the species range
Dist_to_pcs <- Pc_locs_dc_sf %>%
  distinct(Id_survey, geom) %>%
  st_distance(Ayerbe_mod_spp) %>% 
  as_tibble() %>% 
  rename_with(~ Species_list2$Species_ayerbe) %>%
  Cap_snake %>%
  mutate(across(everything(), ~ (.x / 1000) %>% units::drop_units())) %>% 
  bind_cols(distinct(Pc_locs_dc_sf, Id_survey)) %>% 
  relocate(Id_survey, 1)

# Plot an example species to see distance (in km)
if(FALSE){
  # Add Pc_ids & their geometries back in
  Dist_pcs_sf <- Pc_locs_dc_sf %>% 
    distinct(Id_survey, geom) %>% 
    full_join(Dist_to_pcs)
  
  Dist_pcs_sf %>% select(Ramphocelus_carbo) %>%
    rename(Distance = Ramphocelus_carbo) %>%
    mutate(In_out = ifelse(Distance > 0, "Out", "In")) %>%
    ggplot() + 
    geom_sf(data = neCol, color = "green", fill = NA) +
    geom_sf(data = Ayerbe_mod_spp_l2$`Ramphocelus carbo`) +
    geom_sf(aes(color = In_out)) + # Distance
    scale_color_manual(values = c("In" = "black", "Out" = "red"))# +
  #geom_sf(data = Pc_locs_sf, color = "red") 
}

## Clipping
# If point is outside of range by more than the cutoff (in km) set to 0, otherwise set to 1. 
# TO DO - could consider using the actual observed distances in our dataset to inform the cutoff values for each species. At present, the code will eliminate some of our observations (anything further away than the cutoff distance) 
cutoff <- 15
# Meta (Gradient) only: exempt species detected beyond the cutoff from clipping (see below)
Exempt_detected_i <- Pc_Habitat_i == "Gradient"

# Format
Dist_to_pcs2 <- Dist_to_pcs %>%
  left_join(add_year_join) %>% # Add Year_grp 
  arrange(across(all_of(Row_identifier))) %>%
  unite(Row_id, all_of(Row_identifier), sep = ".", remove = FALSE) %>%
  select(-all_of(Row_identifier))

# Clip using predefined cutoff distance
Biogeo_clip <- Dist_to_pcs2 %>%
  mutate(across(where(is.numeric), ~ as.integer(.x < cutoff))) %>%
  column_to_rownames("Row_id") %>%
  t()

# Species (rows) in the same order as y: the distances are in Species_list order, but y is reordered by Spp_order for the latent factors
Biogeo_clip_mat <- Biogeo_clip[Spp_order, ]

# Meta only (Exempt_detected_i): exempt species detected beyond the cutoff. In Meta, the species detected outside their buffered range map (Ortalis guttata, Phaethornis griseogularis, Thamnophilus punctatus) are ones whose maps look wrong for the area, so clipping would discard real detections; these species are treated as in range at every site. Not applied to other subsets, where the maps are to be trusted and detections beyond the cutoff are dropped
if(Exempt_detected_i){
  Detected_sites <- apply(Abund_array, c(1, 2), \(x) any(x > 0, na.rm = TRUE))
  Clip_exempt <- rownames(Biogeo_clip_mat)[rowSums(Detected_sites & Biogeo_clip_mat == 0) > 0]
  print(Clip_exempt)
  Biogeo_clip_mat[Clip_exempt, ] <- 1
}

# spOccupancy frame --------------------------------------------------------
# Multi-species abundance list
msAbu_l <- list(y = Abund_array, abu.covs = Site_covs4, det.covs = Obs_covs_l2, coords = Coords, range.ind = Biogeo_clip_mat)
# spOccupancy matches these by position, so species and sites must be in the same order in y and range.ind
stopifnot(identical(rownames(Biogeo_clip_mat), dimnames(Abund_array)[[1]]), identical(colnames(Biogeo_clip_mat), colnames(Abund_array[, , 1])))

# Convert abundance to occupancy
msOcc_l <- msAbu_l
msOcc_l$y <- ifelse(msAbu_l$y > 0, 1, 0)
names(msOcc_l)[2] <- "occ.covs"

# Save object -------------------------------------------------------------
stop()
Save_name <- "Derived/Rdata/Model_input/Stacked/msOcc_l_meta_278_hab_fix"
# Never overwrite an existing list: fitted models are tied to the exact list they were run on, so each rebuild needs a new Save_name
if (file.exists(paste0(Save_name, ".rds"))) stop("'", Save_name, ".rds' already exists; choose a new Save_name")
saveRDS(msOcc_l, paste0(Save_name, ".rds"))
# Collector-team lookup for this list (team numbers are assigned after subsetting, so they are specific to each list), used to label the detection random effect
Collector_team_join %>%
  select(Collector_team_num, Collector_team, Uniq_db, Year_grp, Registered_by) %>%
  arrange(Collector_team_num) %>%
  write_csv(paste0(Save_name, "_collector_teams.csv"))
# Scaling lookup for this list (original-unit mean and SD of every standardized covariate), used to back-transform plot axes
bind_rows(Scaling_occ, Scaling_det) %>%
  select(Process, Covariate, Mean, SD) %>%
  arrange(Process, Covariate) %>%
  write_csv(paste0(Save_name, "_scaling.csv"))

# EXTRAS ------------------------------------------------------------------
# >Checks -----------------------------------------------------------------
dim(msOcc_l$y)
msOcc_l$occ.covs %>% Na_rows_cols()
msOcc_l$occ.covs$Habitat

# Detection covariates should have NAs in the same locations
Obs_na_l <- map(Obs_covs_l, \(df){
  which_na(df[,start_det_cols:ncols_det])
})

# Ensure that row / column order is the same
check_l <- list(Site_covs3, Obs_covs_l[[1]], Coords_arr)
names(check_l) <- c("Site_covs3", "Obs_covs_l", "Coords_arr")

Order_row_id <- map(check_l, \(df){
  df %>% 
    unite(Row_id, all_of(Row_identifier), sep = ".", remove = FALSE) %>% 
    pull(Row_id)
})

# All should be TRUE
table(Order_row_id$Site_covs3 == Order_row_id$Obs_covs_l)
table(Order_row_id$Obs_covs_l == Order_row_id$Coords_arr)
table(names(Abund_wide_l[[1]])[-c(1:2)] == Order_row_id$Obs_covs_l)
table(names(Biogeo_clip) == Order_row_id$Obs_covs_l)

# If any problems.. Diagnose
probs <- which(!Order_row_id$Site_covs3 == Order_row_id$Obs_covs_l)
Site_covs3 %>% slice(probs) 

# >Species order check ----------------------------------------------------
# Actual observations at sites
obs_sites <- apply(msOcc_l$y, c(1,2), max, na.rm = TRUE)
obs_occ <- rowSums(obs_sites)
sort(obs_occ, decreasing = TRUE) %>% hist()

# Should be none
names(obs_occ[obs_occ == 0])
# Should be TRUE
all(sapply(msOcc_l$y, \(x) identical(rownames(x), rownames(msOcc_l$y[[1]]))))

# >NMDS -------------------------------------------------------------------

obs_sites <- apply(msOcc_l$y, c(1,2), max, na.rm = TRUE) %>% 
  t()

# NEED FT_abu

Birds_mat <- Meta_birds %>% arrange(Id_survey) %>% 
  column_to_rownames("Id_survey") %>% 
  filter(rowSums(.) != 0) %>%
  as.matrix()


# >Plot probability breeding ----------------------------------------------
## Plot in observed data
Prob_breed_tbl %>% 
  ggplot(aes(x = Julian_day, y = Prob_breed, color = Ecoregion)) +
  geom_point(alpha = .2) +
  geom_smooth()

## Plot smoothed 
# Average elevation and latitude by region
Avg_by_reg <- Breed_records %>% summarize(
  Elevation = mean(Elevation, na.rm = TRUE),
  latitude = mean(latitude, na.rm=TRUE),
  .by = region
)

# Generate smoothed data for plotting 
newdat_smooth <- expand.grid(
  doy = 1:365,
  region = levels(Breed_records$region),
  year = round(mean(Breed_records$year, na.rm = TRUE), 0) #,
  #guild = "Invertebrate" # Could select most common guild in our data
) %>% left_join(Avg_by_reg)

# The response here (prob_breed) represents probability an individual (or observation) shows signs of breeding on that day
newdat_smooth2 <- newdat_smooth %>%
  mutate(prob_breed = predict(GAM_region, newdat_smooth, type = "response"))

# Plot smoothed curves 
newdat_smooth2 %>% 
  select(region, doy, prob_breed) %>% 
  tibble() %>% 
  filter(!region %in% c("Unknown", "Amazonia", "Pacific")) %>% 
  ggplot(aes(x = doy, y = prob_breed, color = region)) +
  geom_line()
