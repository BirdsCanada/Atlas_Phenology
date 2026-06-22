# Generate Atlas-3 phenology figures #
# Author: Sarah Mueller
# Last updated: May 15, 2026

# THINGS TO NOTE
# small BCRs lumped into bigger ones
# NU not included as a breeding code in phenology figures
# observations > 30 days from the next observation in their breeding category
#   are considered outliers and can optionally be dropped from figures
# BCR-breeding category combos with only one observation date are dropped from figures

# Set-up -----------------

# load packages
library(sf)
library(tidyverse)
library(cowplot)
library(ggh4x)

# define CRS for Atlas geospatial operations
nad83 <- 4269

##### Atlas-3 codes ##########

# Observed:
# X = observed during breeding season but not in suitable habitat

# Possible:
# H = observed in suitable nesting habitat during breeding season
# S = singing male or adult producing other sounds associated with breeding in 
#     suitable nesting habitat during breeding season

# Probable:
# M = multiple singing/calling/drumming individuals (7+) heard during one visit to 
#     a single square and in suitable nesting habitat during breeding season
# P = pair observed in suitable nesting habitat during breeding season
# T = presumed territory (adult bird in same suitable habitat patch on 2+ visits > 1 week apart)
# D = courtship or displays involving a male and female or antagonistic behaviour
# V = bird visiting probable nest site
# A = agitated behaviour or alarm calls
# B = brood patch or cloacal protuberance
# N = nest-building by wrens or nest hole excavation by woodpeckers

# Confirmed:
# NB = nest building
# DD = distraction display
# FY = recently fledged young (left nest, incapable of sustained flight)
# AE = adult entering, occupying, or leaving nest site
# FS = adult carrying fecal sac
# CF = adult carrying food for young
# NE = nest with eggs
# NY = nest with young

# note that NU is considered a confirmed breeding code, but will not be included
# for phenology graphs 

#### Define simplified codes
# Non-breeding: X
# Pre-nesting: H, S, M, P, T, D
# Nesting: V, A, B, N, NB, DD, AE, FS, CF, NE, NY
#   Nest with eggs: NE
#   Nest with young: NY, FS
# Fledged: FY

# Import and prep Atlas data -----

##### download from NatureCounts and prep if not already done -----------

# # download Atlas 3 data directly from NatureCounts
# atlas3 <- naturecounts::nc_data_dl(collections = "ONATLAS3BE_DO",
#                      info = "Atlas-3 publication",
#                      request_id = 265880,
#                      username = "sdmueller",
#                      timeout = 10000)
# 
# # remove columns that contain only NAs and keep only important columns
# atlas3_clean <- janitor::remove_empty(atlas3, "cols") %>%
#   select(record_id, species_id, SiteCode, utm_square, latitude, longitude,
#          bcr, subnational2_code, iba_site, survey_year, survey_month, survey_day,
#          breeding_rank, ScientificName, Genus, SpecificEpithet,
#          CoordinateUncertaintyInMeters, TimeCollected, JulianDay, CollectorNumber,
#          Remarks, SamplingEventIdentifier, TimeObservationsStarted, TimeObservationsEnded,
#          DurationInHours, NumberOfObservers, EffortMeasurement1, EffortUnits1,
#          ObservationCount, ObservationDescriptor, ObservationDate, AllIndividualsReported,
#          AllSpeciesReported, UTMZone, UTMNorthing, UTMEasting, CommonName,
#          BreedingBirdAtlasCode, Remarks2)
# 
# # save the Atlas3 data
# save(atlas3_clean, file = "data/atlas3_database.Rdata")


##### Import data if already saved -------------------

# load Atlas-3 Rdata object
load("data/atlas3_database.Rdata")

# read in Ontario BCR shapefile
bcr_sf <- read_sf("data/BCRs/Ontario_BCR_buffered.shp") %>%
  # and transform to match Atlas data CRS
  st_transform(crs = st_crs(nad83))
# this has been simplified somewhat, with very small BCRs combined with the nearest
# larger BCR

# Prep data ------------------------------------

# make spatial and prepare for plotting
phenology_sf <- atlas3_clean %>%
  # fix the ones with longitude that should be negative but isn't
  mutate(longitude = ifelse(longitude > 0, longitude*-1, longitude)) %>%
  # make spatial
  st_as_sf(coords = c("longitude",
                                 "latitude"),
                      crs = nad83,
                      remove = F) %>%
  # make an ordered breeding code variable 
  mutate(breeding_code = factor(BreedingBirdAtlasCode,
                                levels = c("X",
                                           "H", "S",
                                           "M", "P", "T", "D", "V", "A", "B", "N",
                                           "NB", "DD", "NU", "FY", "AE", "FS", "CF", "NE", "NY")),
         # make a simplified breeding code variable
         simple_code = factor(case_when(
           # Non-breeding: X
           BreedingBirdAtlasCode == "X" ~ "Non-breeding",
           # Pre-nesting: H, S, M, P, T, D
           BreedingBirdAtlasCode %in% c("H", "S", "M", "P", "T", "D") ~ "Pre-nesting",
           # Nesting: V, A, B, N, NB, DD, NU, AE, FS, CF, NE, NY
           BreedingBirdAtlasCode %in% c("V", "A", "B", "N", "NB", "DD",  
                                        "AE", "FS", "CF", "NE", "NY") ~ "Nesting",
           # Fledged: FY
           BreedingBirdAtlasCode == "FY" ~ "Fledged",
           # otherwise NA
           TRUE ~ NA
         ),
         # and assign order of levels
         levels = c("Non-breeding", "Pre-nesting", "Nesting", "Fledged")),
         # make a nest stage variable
         nest_stage = case_when(
           # Nest with eggs: NE
           BreedingBirdAtlasCode == "NE" ~ "Eggs",
           # Nest with young: NY, FS
           BreedingBirdAtlasCode %in% c("NY", "FS") ~ "Young",
           # otherwise NA
           TRUE ~ NA
         ),
         # get survey date and day of year
         survey_date = ymd(ObservationDate),
         day_of_year = yday(survey_date)) %>%
  # drop records with no breeding code
  drop_na(simple_code) %>%
  # do a spatial join to append names of BCRs to points within them
  st_join(select(bcr_sf, name_en), 
          join = st_intersects) %>%
  rename(bcr_name = name_en) %>%
  # shorten BCR names, lump the two Boreal Softwood regions, and order for display
  mutate(bcr_name = case_when(
           bcr_name %in% c("Boreal Softwood Shield East", "Boreal Softwood Shield West") ~ "Boreal Softwood",
           bcr_name == "Lower Great lakes / St. Lawrence Plain" ~ "Lower Great Lakes",
           bcr_name == "Boreal Hardwood Transition" ~ "Boreal Hardwood",
           T ~ bcr_name
         ),
         bcr = factor(bcr_name,
                      levels = c("Lower Great Lakes",
                                 "Boreal Hardwood",
                                 "Boreal Softwood",
                                 "Hudson Plains")))


# check BCRs
table(phenology_sf$bcr, useNA = "ifany")
# all Atlas points have a BCR assigned

# Function to generate phenology figures ----------------

# color palette for the figure
code_colors <- viridis::viridis_pal(begin = 0.2,
                                    option = "D")(4)

# pass a scientific name
# specify whether to include outlying dates or not 
#   these are dates > 30 days from the next closest observation in the code category
# and optionally a dataframe and a color palette
generate_phenology_figure <- function(scientific_name, 
                                      df = phenology_sf, 
                                      include_outliers = c(T, F),
                                      palette = code_colors){
  
  # filter Atlas data for the focal species
  species_data <- df %>%
    # check whether ScientificName in the full dataframe contains the specified
    # scientific name (will include subspecies)
    filter(str_detect(ScientificName, scientific_name)) %>%
    # normalize all dates to same reference year for plotting
    mutate(survey_date2 = make_date(year = 2021,
                                    month = survey_month,
                                    day = survey_day)) %>%
    # fix error that turns survey date "2024-02-28" into Feb 29
    mutate(survey_date2 = as.Date(ifelse(survey_date == "2024-02-28",
                                         make_date(year = 2021,
                                                   month = 2,
                                                   day = 28),
                                         survey_date2),
                                  origin = "1970-01-01")) %>%
    # rename new survey date column and drop original
    select(-survey_date) %>%
    rename(survey_date = survey_date2) %>%
    # drop breeding code-BCR combos that have data on only one date
    group_by(simple_code, bcr) %>%
    mutate(n_dates = length(unique(survey_date))) %>% # number of obs dates in the code-bcr group
    filter(n_dates > 1) %>%
    ungroup()
  
  # find outlier dates
  outlier_dates <- species_data %>%
    # check for outliers in survey date
    # check distance between dates of same breeding code
    group_by(simple_code) %>%
    arrange(survey_date, .by_group = T) %>%
    # calculate distance to nearest neighboring observation
    # observations at start/end of breeding code groups have NAs
    mutate(dist_prev = as.numeric(survey_date - lag(survey_date)),
           dist_next = as.numeric(lead(survey_date) - survey_date)) %>%
    # check for outlying dates
    mutate(# get the mean date for the group
      mean_date = mean(survey_date),
      # outlier if:
      # 1) the distance to the next record is > 30 and it's earlier than 
      # the mean date for the group (early outlier)
      # 2) the distance to the previous record is > 30 and it's later than 
      # the mean date for the group (late outlier)
      # get the date if it is an outlier
      outlier_date = as.Date(ifelse((dist_next > 30 & survey_date < mean_date) |
                                      (dist_prev > 30 & survey_date > mean_date),
                                    survey_date,
                                    NA),
                             origin = "1970-01-01")) %>%
    drop_na(outlier_date) %>%
    pull(outlier_date) %>%
    unique()
  
  # if include_outliers = F, remove outlying dates from species_data
  if(!include_outliers){
    species_data <- species_data %>%
      filter(!survey_date %in% outlier_dates)
  }
  
  #### Only map if species has appropriate data
  
  if(nrow(species_data) > 0){
    
    # summarize mean and SD dates of nests with eggs and young
    species_summary <- species_data %>%
      st_drop_geometry() %>%
      mutate(eggs_young = case_when(
        # Nest with eggs: NE
        breeding_code == "NE" ~ "eggs",
        # Nest with young: NY or FS
        breeding_code %in% c("NY", "FS") ~ "young",
        # Otherwise NA
        T ~ NA
      )) %>%
      drop_na(eggs_young) %>%
      group_by(bcr, eggs_young, simple_code) %>%
      summarize(sd = sd(survey_date),
                survey_date = mean(survey_date),
                n = n()) %>%
      ungroup()
    
    # sample size summaries
    sample_summary <- species_data %>%
      st_drop_geometry() %>%
      group_by(bcr, simple_code) %>%
      summarize(n_obs = n(),
                max_date = max(survey_date),
                min_date = min(survey_date)) %>%
      ungroup() %>%
      mutate(max_date_all = max(max_date),
             min_date_all = min(min_date))
    
    # constants to adjust the offset of the sample size annotation
    # different constant for some species
    if(scientific_name %in% c("Picoides dorsalis",
                              "Setophaga caerulescens",
                              "Polioptila caerulea",
                              "Vermivora cyanoptera",
                              "Thryothorus ludovicianus",
                              "Oporornis agilis",
                              "Calidris alpina",
                              "Ammodramus savannarum",
                              "Catharus minimus",
                              "Setophaga citrina",
                              "Aythya affinis",
                              "Mimus polyglottos",
                              "Progne subis",
                              "Melanerpes erythrocephalus",
                              "Acanthis flammea",
                              "Picoides arcticus")){
      
      date_adj <- -3
      v_adj <- -0.8
      
    }else if(scientific_name %in% c("Himantopus mexicanus",
                                    "Coragyps atratus",
                                    "Passerina caerulea",
                                    "Podiceps nigricollis",
                                    "Streptopelia decaocto",
                                    "Sterna forsteri",
                                    "Perdix perdix",
                                    "Zonotrichia querula",
                                    "Podiceps auritus",
                                    "Limosa haemastica",
                                    "Rallus elegans",
                                    "Setophaga kirtlandii",
                                    "Calamospiza melanocorys",
                                    "Pavo cristatus",
                                    "Geothlypis formosa",
                                    "Chondestes grammacus",
                                    "Hydrocoloeus minutus",
                                    "Clangula hyemalis",
                                    "Parkesia motacilla",
                                    "Colinus virginianus",
                                    "Lanius borealis",
                                    "Stercorarius parasiticus",
                                    "Calidris melanotos",
                                    "Charadrius melodus",
                                    "Protonotaria citrea",
                                    "Calcarius pictus",
                                    "Anser caerulescens",
                                    "Egretta thula",
                                    "Anthus spragueii",
                                    "Calidris himantopus",
                                    "Piranga rubra",
                                    "Melanitta perspicillata",
                                    "Cygnus columbianus",
                                    "Bartramia longicauda",
                                    "Vireo griseus",
                                    "Zenaida asiatica",
                                    "Helmitheros vermivorum",
                                    "Icteria virens",
                                    "Nyctanassa violacea",
                                    "Setophaga dominica",
                                    "Empidonax virescens",
                                    "Sterna paradisaea",
                                    "Branta hutchinsii",
                                    "Antrostomus carolinensis",
                                    "Lagopus lagopus")){
      
      date_adj <- -6
      v_adj <- -2
      
    }else if(scientific_name %in% c("Ammospiza nelsoni",
                                    "Surnia ulula",
                                    "Buteo lagopus",
                                    "Limnodromus griseus",
                                    "Tyrannus verticalis")){
      
      date_adj <- -6
      v_adj <- -1
      
    }else if(scientific_name %in% c("Megascops asio",
                                    "Corvus ossifragus")){
      
      date_adj <- 5
      v_adj <- -2
      
    }else if(scientific_name %in% c("Cyanocitta cristata")){
      
      date_adj <- 14
      v_adj <- -2
      
    }else if(scientific_name %in% c("Sayornis saya")){
      
      date_adj <- -4
      v_adj <- -0.8
      
    }else{
      
      # same constant for all other species
      date_adj <- 5
      v_adj <- -0.8
      
    }
    
    # generate the phenology figure
    # violin plot grouped by code and BCR
    species_plot <- ggplot(species_data,
                           aes(survey_date, 
                               bcr, 
                               fill = simple_code)) +
      geom_violin(color = NA) +
      geom_pointrange(data = species_summary, 
                      aes(x = survey_date,
                          y = bcr,
                          xmin = survey_date - sd,
                          xmax = survey_date + sd,
                          shape = eggs_young),
                      position = position_dodge(width = 0.75),
                      color = "black",
                      size = 0.5) +
      scale_x_date(date_labels = "%b %d",
                   # add a little space to right side of x axis for annotations
                   limits = c(sample_summary$min_date_all[1], 
                              sample_summary$max_date_all[1] + 8)) +
      facet_wrap2(~simple_code, 
                  ncol = 1,
                  drop = F,
                  strip.position = "right",
                  strip = strip_themed(background_y = elem_list_rect(fill = code_colors),
                                       text_y = elem_list_text(color = c("white", "white", "black", "black")))) +
      scale_fill_manual(values = code_colors, drop = F) +
      guides(fill = "none") +
      labs(shape = "Nest stage",
           x = "Date") +
      theme_cowplot() +
      theme(axis.title.y = element_blank(),
            legend.position = "bottom",
            legend.justification = "right") +
      # add sample size annotations
      geom_text(data = sample_summary,
                aes(x = max_date_all - date_adj,
                    y = bcr,label = paste0("n = ", n_obs), vjust = v_adj),
                inherit.aes = F,
                size = 3.5) 
      
    return(species_plot)
    
  }
}

# Read in species list --------------

# all species accounts in Atlas3
species_list <- read_csv("data/atlas3_specieslist.csv")

# Generate and save figures for all species -----------------

# path for output directory to save figures
output_dir <- "output/phenology_figures"

# create the directory if it doesn't exist already
if (!dir.exists(output_dir)) dir.create(output_dir)

# loop through the species account list and generate and save figures
for(i in c(1:nrow(species_list))){
  
  # get the scientific name of species i
  species <- species_list$ScientificName[i]
  
  # generate phenology figure for species i
  phen_fig <- generate_phenology_figure(species, include_outliers = F)
  
  # if the figure exists, save it
  if(!is.null(phen_fig)){
  
  # generate a file name
  file_name <- paste0(str_replace_all(species_list$CommonName[i], " ", ""),
                      ".jpg")
  
  # generate path
  phen_path <- file.path(output_dir, file_name)
  
  # save the file
  ggsave(phen_path,
         height = 7,
         width = 6)
  }
}

