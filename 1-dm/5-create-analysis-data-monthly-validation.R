###################################################
# Senegal MDA transportability analysis
# Create analysis dataset
# Merge trial data with covariates
###################################################
rm(list=ls())
source(paste0(here::here(), "/0-config.R"))
library(sp)
library(sf)
library(leaflet)
library(geosphere)
library(readstata13)
library(terra)
library(assertthat)

# merge trial datasets with spatial variables (e.g., commune) --------------------------------
# load in trial data
data_raw <- read_excel(trial_data1_path)

# load in adjustment covariates used in the trial
adjustment_covs <- read.dta13(trial_data3_path)

# merge adjustment covariates with data
data <- left_join(data_raw, adjustment_covs, by = c("Village" = "VilRes", "trial_year"))


# merge the different shapefile polygon ids with the trial data   --------------------------------

# load shape file for Senegal
SEN_Adm_4 = raster::getData(name = "GADM",  country = "SEN",  level = 4)
SEN_Adm_4_sf = st_as_sf(SEN_Adm_4)

# merge village center points with village shape files
village_spdf = SpatialPointsDataFrame(coords = data[,c("village.long", "village.lat")],
                                      data = data[,c("Village","village.long", "village.lat")],
                                      proj4string = CRS("+proj=longlat +datum=WGS84"))

# merge senegal adm 4 shape file with village
village_sf <- st_as_sf(village_spdf)
combined_commune_village <- st_join(village_sf, SEN_Adm_4_sf) %>% as.data.frame() %>%
  dplyr::select(Village, village.long, village.lat, GID_0:NAME_4) %>%
  distinct()

## merge trial data with admin level 4 shape file labels
data_analysis <- data %>%
  left_join(combined_commune_village, by = c("Village", "village.lat", "village.long"))


# process effect modifier datasets ------------------------------------------------

# load in effect modifier data
trial_hull_modifiers_full <-readRDS(paste0(data_path, "Full modifiers/trial_hull_modifiers_full_monthly.RDS"))

# separate by variables that are fixed vs. varying
modifiers_fixed <- trial_hull_modifiers_full %>% dplyr::select(ID, pop_density:age_above_20_percent)

# process time-varying covariates --------------------------------
modifiers_varying <- trial_hull_modifiers_full %>% dplyr::select(ID,
                                                 starts_with("senegal_precip_mean_"),
                                                 starts_with("senegal_precip_min_"),
                                                 starts_with("senegal_precip_max_"),
                                                 starts_with("mean_LST_Day_"),
                                                 starts_with("mean_LST_Night_"),
                                                 starts_with("EVI_"),
                                                 starts_with("sw_"),
                                                 starts_with("nighttime_light_")) %>%
  # remove infinite and NaN values
  mutate(across(everything(), ~replace(., is.nan(.) | is.infinite(.), NA)))


## Reshape time varying modifiers from wide to long ------------------------------
extract_year_month <- function(col_name) {
  parts <- str_match(col_name, "(\\d{4})_(\\d{2})$")
  if (!is.na(parts[1])) {
    return(list(year = parts[2], month = parts[3]))
  } else {
    return(list(year = NA, month = NA))
  }
}

long_data <- modifiers_varying %>%
  pivot_longer(
    cols = -c(ID),
    names_to = c(".value", "year", "month"),
    names_pattern = "(.+)_(\\d{4})_(\\d{2})"
  ) %>%
  mutate(
    year = as.integer(year),
    month = as.integer(month)
  )

# combined fixed and varying modifiers
modifiers_all <- full_join(long_data, modifiers_fixed, by = "ID")

# create temporal variables ------------------------------------------------
data_trial <- data_analysis %>%
  mutate(S=1) %>%
  mutate(date = as.Date(month, format = "%Y-%m-%d")) %>%
  mutate(month = month(date)) %>%
  mutate(season = ifelse(month %in% 6:9, "rainy", "dry"))  %>%
  filter(month>=7) %>%
  rename(year = trial_year)

# Create analysis dataset with non-trial areas  -----------------------------------------------

# Combine trial data and non trial data ------------------------------
data_transport <- modifiers_all %>% mutate(S = 0)

data_transport <- data_transport %>%
  arrange(year, month) %>%
  mutate(
    precip_mean_t1 = lag(senegal_precip_mean_total, 1),
    precip_mean_t2 = lag(senegal_precip_mean_total, 2),
    precip_min_t1 = lag(senegal_precip_min_total, 1),
    precip_min_t2 = lag(senegal_precip_min_total, 2),
    precip_max_t1 = lag(senegal_precip_max_total, 1),
    precip_max_t2 = lag(senegal_precip_max_total, 2),
    temp_mean_Day_t0 = mean_LST_Day,
    temp_mean_Day_t1 = lag(mean_LST_Day, 1),
    temp_mean_Day_t2 = lag(mean_LST_Day, 2),
    temp_mean_Night_t0 = mean_LST_Night,
    temp_mean_Night_t1 = lag(mean_LST_Night, 1),
    temp_mean_Night_t2 = lag(mean_LST_Night, 2),
    EVI_t1 = lag(EVI, 1),
    EVI_t2 = lag(EVI, 2)
  )

# drop individual month covariates
data_transport <- data_transport %>%
  dplyr::select(-senegal_precip_mean_total:-EVI)
saveRDS(data_transport, paste0(data_path, "analysis-data-all-monthly-validation.RDS"))


