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
modifiers_commune <- readRDS(paste0(data_path, "/Full modifiers/SEN_Adm4_modifiers_full_monthly.RDS"))
modifiers_trial_village <- readRDS(paste0(data_path, "/Full modifiers/trial_clusters_modifiers_full_monthly.RDS"))

# separate by variables that are fixed vs. varying
modifiers_commune_fixed <- modifiers_commune %>%
  dplyr::select(c(NAME_2, GID_4,NAME_4,malaria_prevalence, malaria_incidence,
                  hf_walk_time_mean, hf_motorized_time_mean,
                  pop_density,age_under_5_percent,age_5_to_9_percent,
                  age_10_to_19_percent, age_above_20_percent,
                  SEN_elevation))

modifiers_trial_village_fixed <- modifiers_trial_village %>%
  rename(pop_density = PD) %>%
  dplyr::select(c(Village, malaria_prevalence, malaria_incidence,
                  hf_walk_time_mean, hf_motorized_time_mean,
                  pop_density,age_under_5_percent,age_5_to_9_percent,
                  age_10_to_19_percent, age_above_20_percent,
                  SEN_elevation))

# process time-varying covariates --------------------------------
modifiers_commune_varying <- modifiers_commune %>% dplyr::select(NAME_3, GID_3, NAME_4, GID_4,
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

modifiers_trial_village_varying <- modifiers_trial_village %>% dplyr::select(Village,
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

long_data_commune <- modifiers_commune_varying %>%
  pivot_longer(
    cols = -c(NAME_3, GID_3, NAME_4, GID_4),
    names_to = c(".value", "year", "month"),
    names_pattern = "(.+)_(\\d{4})_(\\d{2})"
  ) %>%
  mutate(
    year = as.integer(year),
    month = as.integer(month)
  ) %>%
  dplyr::select(-c(NAME_3, GID_3, NAME_4))

long_data_trial_village <- modifiers_trial_village_varying %>%
  pivot_longer(
    cols = -c(Village),
    names_to = c(".value", "year", "month"),
    names_pattern = "(.+)_(\\d{4})_(\\d{2})"
  ) %>%
  mutate(
    year = as.integer(year),
    month = as.integer(month)
  )

# combined fixed and varying modifiers
modifiers_all_commune <- full_join(long_data_commune, modifiers_commune_fixed, by = "GID_4")
modifiers_all_trial_village <- full_join(long_data_trial_village, modifiers_trial_village_fixed, by = "Village")

# create temporal variables ------------------------------------------------
data_trial <- data_analysis %>%
  mutate(S=1) %>%
  mutate(date = as.Date(month, format = "%Y-%m-%d")) %>%
  mutate(month = month(date)) %>%
  mutate(season = ifelse(month %in% 6:9, "rainy", "dry"))  %>%
  filter(month>=7) %>%
  rename(year = trial_year)

# Create analysis dataset with non-trial areas  -----------------------------------------------

# merge trial data with time-fixed modifiers
# trial_modifiers <- modifiers_all %>% filter(GID_4 %in% unique(data_trial$GID_4))
data_trial_modifiers <- left_join(data_trial, modifiers_all_trial_village, by = c("Village","year", "month"))

# Combine trial data and non trial data ------------------------------
data_transport <- bind_rows(data_trial_modifiers, modifiers_all_commune) %>%
  mutate(S = ifelse(is.na(S), 0, S))

data_transport <- data_transport %>%
  arrange(GID_4, Village, year, month) %>%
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
    EVI_t2 = lag(EVI, 2),
    sw_t0 = sw,
    sw_t1 = lag(sw, 1),
    sw_t2 = lag(sw, 2)
  )

# drop individual month covariates
data_transport <- data_transport %>%
  dplyr::select(GID_0:NAME_3, GID_4, NAME_4, Village, year, month, S, village.lat,
                village.long, hf.long, hf.lat, arm, month, year, numcases, avgpop_2021,
                popunder10_2019, bl_smearpos_prev, distHP_km, pop2019, ir, old_dsdom,
                Healthfacility, txstrata, avgpop_under10_2021, vnum, treat, olddsdom,
                DistanceauPSkm, Pop_under10, malariaprevalence,
                nighttime_light, malaria_prevalence, malaria_incidence, hf_walk_time_mean,
                hf_motorized_time_mean, pop_density, age_under_5_percent, age_5_to_9_percent,
                age_10_to_19_percent, age_above_20_percent, SEN_elevation,
                precip_mean_t1, precip_mean_t2, precip_min_t1, precip_min_t2, precip_max_t1,
                precip_max_t2, temp_mean_Day_t0, temp_mean_Day_t1, temp_mean_Day_t2,
                temp_mean_Night_t0, temp_mean_Night_t1, temp_mean_Night_t2, EVI_t1, EVI_t2,
                sw_t0, sw_t1, sw_t2)

# create binary indicators for above/below median
# in monthly variables from precip_mean_t1 to nighttime_light_t2
data_transport <- data_transport %>%
  mutate(across(c(malaria_prevalence:hf_motorized_time_mean, precip_mean_t1:sw_t2),
                .fns = list(above_median = ~ifelse(. > median(., na.rm = TRUE), 1, 0)),
                .names = "{.col}_above_median")) %>%
  mutate(mda = ifelse(arm=="MDA", 1, 0))

# create indicator for SMC areas ---------------------------------------------------
# read in SMC shape file
SMC_shape <- sf::st_read(paste0(shapefile_path, "SEN_SMC_regions.shp"))

# restrict to areas where SMC has been offered
# Senegal adm2 names
SMC_names <- unique(SMC_shape$ADM2_FR)

# Merge with original data to plot
data_transport <- data_transport %>% mutate(SMC_area = ifelse(NAME_2 %in% c(SMC_names,"Médina Yoro Foula","Koupentoum"), 1, 0))

# merge in vnum and vilpopavg and year for all 3 years
vnum_year <- data %>%  dplyr::select(Village, vnum, vilpopavg) %>% distinct() %>% filter(!is.na(vnum))
data_transport <- left_join(data_transport, vnum_year, by = "Village") %>%
  dplyr::select(-c(vnum.x)) %>%
  rename(vnum = vnum.y)

# merge in dsdom_atcasetime.x for 2022
trial_2022 <-read.dta13(trial_data2_path)
trial_2022 <- trial_2022 %>%
  dplyr::select(trial_year, vnum, dsdom_atcasetime, malariaprevalence,
                Pop_under10, DistanceauPSkm, olddsdom) %>%
  distinct() %>%
  rename(year=trial_year)

data_transport <- left_join(data_transport, trial_2022, by =c("year","vnum")) %>%
  dplyr::select(-c( Pop_under10.x, DistanceauPSkm.x, olddsdom.x,malariaprevalence.x)) %>%
  rename(
         Pop_under10 = Pop_under10.y,
         DistanceauPSkm = DistanceauPSkm.y,
         olddsdom = olddsdom.y,
         malariaprevalence = malariaprevalence.y)

# save dataset for transportability analysis
write.csv(data_transport %>% dplyr::select(-c(village.lat, village.long,
                                              hf.lat, hf.long)),
          paste0(data_path, "analysis-data-all-monthly.csv"),
          row.names = FALSE)


saveRDS(data_transport, paste0(data_path, "analysis-data-all-monthly.RDS"))



# aggregate over months for stata analysis
data_transport <- readRDS(paste0(data_path, "analysis-data-all-monthly.RDS"))

trial_data_year <- data_transport %>%
  filter(month>=7) %>%
  filter(S == 1) %>%
  mutate(numcases=as.numeric(numcases),
         temp_mean_Day_t0 = as.numeric(temp_mean_Day_t0),
         temp_mean_Day_t1 = as.numeric(temp_mean_Day_t1),
         ageu10 = (avgpop_under10_2021/avgpop_2021)*100)  %>%
  group_by(year, arm, vnum) %>%
  summarise(
    numcases = sum(numcases, na.rm = TRUE),
    across(c(malariaprevalence, DistanceauPSkm,
             Pop_under10, vilpopavg, dsdom_atcasetime, olddsdom,
             malaria_prevalence, pop_density,
             nighttime_light:hf_motorized_time_mean,
             precip_mean_t1:sw_t2, ageu10),
           ~ mean(.x, na.rm = TRUE)),
    .groups = "drop")

# obtain year-specific median for each year ----------------------------------------------

median_precip_min_t1_2020 = median(trial_data_year$precip_min_t1[trial_data_year$year==2020], na.rm=T)
median_precip_mean_t1_2020 = median(trial_data_year$precip_mean_t1[trial_data_year$year==2020], na.rm=T)
median_precip_max_t1_2020 = median(trial_data_year$precip_max_t1[trial_data_year$year==2020], na.rm=T)
median_precip_min_t2_2020 = median(trial_data_year$precip_min_t2[trial_data_year$year==2020], na.rm=T)
median_precip_mean_t2_2020 = median(trial_data_year$precip_mean_t2[trial_data_year$year==2020], na.rm=T)
median_precip_max_t2_2020 = median(trial_data_year$precip_max_t2[trial_data_year$year==2020], na.rm=T)
median_temp_mean_Day_t0_2020 = median(trial_data_year$temp_mean_Day_t0[trial_data_year$year==2020], na.rm=T)
median_temp_mean_Day_t1_2020 = median(trial_data_year$temp_mean_Day_t1[trial_data_year$year==2020], na.rm=T)
median_temp_mean_Day_t2_2020 = median(trial_data_year$temp_mean_Day_t2[trial_data_year$year==2020], na.rm=T)
median_temp_mean_Night_t0_2020 = median(trial_data_year$temp_mean_Night_t0[trial_data_year$year==2020], na.rm=T)
median_temp_mean_Night_t1_2020 = median(trial_data_year$temp_mean_Night_t1[trial_data_year$year==2020], na.rm=T)
median_temp_mean_Night_t2_2020 = median(trial_data_year$temp_mean_Night_t2[trial_data_year$year==2020], na.rm=T)
median_EVI_t1_2020 = median(trial_data_year$EVI_t1[trial_data_year$year==2020], na.rm=T)
median_EVI_t2_2020 = median(trial_data_year$EVI_t2[trial_data_year$year==2020], na.rm=T)
median_sw_t0_2020 = median(trial_data_year$sw_t0[trial_data_year$year==2020], na.rm=T)
median_sw_t1_2020 = median(trial_data_year$sw_t1[trial_data_year$year==2020], na.rm=T)
median_sw_t2_2020 = median(trial_data_year$sw_t2[trial_data_year$year==2020], na.rm=T)
median_pop_density_2020 = median(trial_data_year$pop_density[trial_data_year$year==2020], na.rm=T)
median_nighttime_light_2020 = median(trial_data_year$nighttime_light[trial_data_year$year==2020], na.rm=T)

median_precip_min_t1_2021 = median(trial_data_year$precip_min_t1[trial_data_year$year==2021], na.rm=T)
median_precip_mean_t1_2021 = median(trial_data_year$precip_mean_t1[trial_data_year$year==2021], na.rm=T)
median_precip_max_t1_2021 = median(trial_data_year$precip_max_t1[trial_data_year$year==2021], na.rm=T)
median_precip_min_t2_2021 = median(trial_data_year$precip_min_t2[trial_data_year$year==2021], na.rm=T)
median_precip_mean_t2_2021 = median(trial_data_year$precip_mean_t2[trial_data_year$year==2021], na.rm=T)
median_precip_max_t2_2021 = median(trial_data_year$precip_max_t2[trial_data_year$year==2021], na.rm=T)
median_temp_mean_Day_t0_2021 = median(trial_data_year$temp_mean_Day_t0[trial_data_year$year==2021], na.rm=T)
median_temp_mean_Day_t1_2021 = median(trial_data_year$temp_mean_Day_t1[trial_data_year$year==2021], na.rm=T)
median_temp_mean_Day_t2_2021 = median(trial_data_year$temp_mean_Day_t2[trial_data_year$year==2021], na.rm=T)
median_temp_mean_Night_t0_2021 = median(trial_data_year$temp_mean_Night_t0[trial_data_year$year==2021], na.rm=T)
median_temp_mean_Night_t1_2021 = median(trial_data_year$temp_mean_Night_t1[trial_data_year$year==2021], na.rm=T)
median_temp_mean_Night_t2_2021 = median(trial_data_year$temp_mean_Night_t2[trial_data_year$year==2021], na.rm=T)
median_EVI_t1_2021 = median(trial_data_year$EVI_t1[trial_data_year$year==2021], na.rm=T)
median_EVI_t2_2021 = median(trial_data_year$EVI_t2[trial_data_year$year==2021], na.rm=T)
median_sw_t0_2021 = median(trial_data_year$sw_t0[trial_data_year$year==2021], na.rm=T)
median_sw_t1_2021 = median(trial_data_year$sw_t1[trial_data_year$year==2021], na.rm=T)
median_sw_t2_2021 = median(trial_data_year$sw_t2[trial_data_year$year==2021], na.rm=T)
median_pop_density_2021 = median(trial_data_year$pop_density[trial_data_year$year==2021], na.rm=T)
median_nighttime_light_2021 = median(trial_data_year$nighttime_light[trial_data_year$year==2021], na.rm=T)

median_precip_min_t1_2022 = median(trial_data_year$precip_min_t1[trial_data_year$year==2022], na.rm=T)
median_precip_mean_t1_2022 = median(trial_data_year$precip_mean_t1[trial_data_year$year==2022], na.rm=T)
median_precip_max_t1_2022 = median(trial_data_year$precip_max_t1[trial_data_year$year==2022], na.rm=T)
median_precip_min_t2_2022 = median(trial_data_year$precip_min_t2[trial_data_year$year==2022], na.rm=T)
median_precip_mean_t2_2022 = median(trial_data_year$precip_mean_t2[trial_data_year$year==2022], na.rm=T)
median_precip_max_t2_2022 = median(trial_data_year$precip_max_t2[trial_data_year$year==2022], na.rm=T)
median_temp_mean_Day_t0_2022 = median(trial_data_year$temp_mean_Day_t0[trial_data_year$year==2022], na.rm=T)
median_temp_mean_Day_t1_2022 = median(trial_data_year$temp_mean_Day_t1[trial_data_year$year==2022], na.rm=T)
median_temp_mean_Day_t2_2022 = median(trial_data_year$temp_mean_Day_t2[trial_data_year$year==2022], na.rm=T)
median_temp_mean_Night_t0_2022 = median(trial_data_year$temp_mean_Night_t0[trial_data_year$year==2022], na.rm=T)
median_temp_mean_Night_t1_2022 = median(trial_data_year$temp_mean_Night_t1[trial_data_year$year==2022], na.rm=T)
median_temp_mean_Night_t2_2022 = median(trial_data_year$temp_mean_Night_t2[trial_data_year$year==2022], na.rm=T)
median_EVI_t1_2022 = median(trial_data_year$EVI_t1[trial_data_year$year==2022], na.rm=T)
median_EVI_t2_2022 = median(trial_data_year$EVI_t2[trial_data_year$year==2022], na.rm=T)
median_sw_t0_2022 = median(trial_data_year$sw_t0[trial_data_year$year==2022], na.rm=T)
median_sw_t1_2022 = median(trial_data_year$sw_t1[trial_data_year$year==2022], na.rm=T)
median_sw_t2_2022 = median(trial_data_year$sw_t2[trial_data_year$year==2022], na.rm=T)
median_pop_density_2022 = median(trial_data_year$pop_density[trial_data_year$year==2022], na.rm=T)
median_nighttime_light_2022 = median(trial_data_year$nighttime_light[trial_data_year$year==2022], na.rm=T)

median_hf_walk_time = median(trial_data_year$hf_walk_time_mean, na.rm=T)
median_hf_motorized_time = median(trial_data_year$hf_motorized_time_mean, na.rm=T)
median_age_u10 = median(trial_data_year$ageu10, na.rm=T)

# calculate indicators for above/below median ----------------------------------------------
trial_data_year$hf_motorized_time_above_median = ifelse(trial_data_year$hf_motorized_time_mean > median_hf_motorized_time, 1, 0)
trial_data_year$hf_walk_time_above_median = ifelse(trial_data_year$hf_walk_time_mean > median_hf_walk_time, 1, 0)
trial_data_year$age_u10_above_median = ifelse(trial_data_year$ageu10 > median_age_u10, 1, 0)


trial_data_year$precip_min_t1_above_median[trial_data_year$year==2020] = ifelse(trial_data_year$precip_min_t1[trial_data_year$year==2020] > median_precip_min_t1_2020, 1, 0)
trial_data_year$precip_mean_t1_above_median[trial_data_year$year==2020] = ifelse(trial_data_year$precip_mean_t1[trial_data_year$year==2020] > median_precip_mean_t1_2020, 1, 0)
trial_data_year$precip_max_t1_above_median[trial_data_year$year==2020] = ifelse(trial_data_year$precip_max_t1[trial_data_year$year==2020] > median_precip_max_t1_2020, 1, 0)
trial_data_year$precip_min_t2_above_median[trial_data_year$year==2020] = ifelse(trial_data_year$precip_min_t2[trial_data_year$year==2020] > median_precip_min_t2_2020, 1, 0)
trial_data_year$precip_mean_t2_above_median[trial_data_year$year==2020] = ifelse(trial_data_year$precip_mean_t2[trial_data_year$year==2020] > median_precip_mean_t2_2020, 1, 0)
trial_data_year$precip_max_t2_above_median[trial_data_year$year==2020] = ifelse(trial_data_year$precip_max_t2[trial_data_year$year==2020] > median_precip_max_t2_2020, 1, 0)
trial_data_year$temp_mean_Day_t0_above_median[trial_data_year$year==2020] = ifelse(trial_data_year$temp_mean_Day_t0[trial_data_year$year==2020] > median_temp_mean_Day_t0_2020, 1, 0)
trial_data_year$temp_mean_Day_t1_above_median[trial_data_year$year==2020] = ifelse(trial_data_year$temp_mean_Day_t1[trial_data_year$year==2020] > median_temp_mean_Day_t1_2020, 1, 0)
trial_data_year$temp_mean_Day_t2_above_median[trial_data_year$year==2020] = ifelse(trial_data_year$temp_mean_Day_t2[trial_data_year$year==2020] > median_temp_mean_Day_t2_2020, 1, 0)
trial_data_year$temp_mean_Night_t0_above_median[trial_data_year$year==2020] = ifelse(trial_data_year$temp_mean_Night_t0[trial_data_year$year==2020] > median_temp_mean_Night_t0_2020, 1, 0)
trial_data_year$temp_mean_Night_t1_above_median[trial_data_year$year==2020] = ifelse(trial_data_year$temp_mean_Night_t1[trial_data_year$year==2020] > median_temp_mean_Night_t1_2020, 1, 0)
trial_data_year$temp_mean_Night_t2_above_median[trial_data_year$year==2020] = ifelse(trial_data_year$temp_mean_Night_t2[trial_data_year$year==2020] > median_temp_mean_Night_t2_2020, 1, 0)
trial_data_year$EVI_t1_above_median[trial_data_year$year==2020] = ifelse(trial_data_year$EVI_t1[trial_data_year$year==2020] > median_EVI_t1_2020, 1, 0)
trial_data_year$EVI_t2_above_median[trial_data_year$year==2020] = ifelse(trial_data_year$EVI_t2[trial_data_year$year==2020] > median_EVI_t2_2020, 1, 0)
trial_data_year$sw_t0_above_median[trial_data_year$year==2020] = ifelse(trial_data_year$sw_t0[trial_data_year$year==2020] > median_sw_t0_2020, 1, 0)
trial_data_year$sw_t1_above_median[trial_data_year$year==2020] = ifelse(trial_data_year$sw_t1[trial_data_year$year==2020] > median_sw_t1_2020, 1, 0)
trial_data_year$sw_t2_above_median[trial_data_year$year==2020] = ifelse(trial_data_year$sw_t2[trial_data_year$year==2020] > median_sw_t2_2020, 1, 0)
trial_data_year$pop_density_above_median[trial_data_year$year==2020] = ifelse(trial_data_year$pop_density[trial_data_year$year==2020] > median_pop_density_2020, 1, 0)
trial_data_year$nighttimelight_above_median[trial_data_year$year==2020] = ifelse(trial_data_year$nighttime_light[trial_data_year$year==2020] > median_nighttime_light_2020, 1, 0)

trial_data_year$precip_min_t1_above_median[trial_data_year$year==2021] = ifelse(trial_data_year$precip_min_t1[trial_data_year$year==2021] > median_precip_min_t1_2021, 1, 0)
trial_data_year$precip_mean_t1_above_median[trial_data_year$year==2021] = ifelse(trial_data_year$precip_mean_t1[trial_data_year$year==2021] > median_precip_mean_t1_2021, 1, 0)
trial_data_year$precip_max_t1_above_median[trial_data_year$year==2021] = ifelse(trial_data_year$precip_max_t1[trial_data_year$year==2021] > median_precip_max_t1_2021, 1, 0)
trial_data_year$precip_min_t2_above_median[trial_data_year$year==2021] = ifelse(trial_data_year$precip_min_t2[trial_data_year$year==2021] > median_precip_min_t2_2021, 1, 0)
trial_data_year$precip_mean_t2_above_median[trial_data_year$year==2021] = ifelse(trial_data_year$precip_mean_t2[trial_data_year$year==2021] > median_precip_mean_t2_2021, 1, 0)
trial_data_year$precip_max_t2_above_median[trial_data_year$year==2021] = ifelse(trial_data_year$precip_max_t2[trial_data_year$year==2021] > median_precip_max_t2_2021, 1, 0)
trial_data_year$temp_mean_Day_t0_above_median[trial_data_year$year==2021] = ifelse(trial_data_year$temp_mean_Day_t0[trial_data_year$year==2021] > median_temp_mean_Day_t0_2021, 1, 0)
trial_data_year$temp_mean_Day_t1_above_median[trial_data_year$year==2021] = ifelse(trial_data_year$temp_mean_Day_t1[trial_data_year$year==2021] > median_temp_mean_Day_t1_2021, 1, 0)
trial_data_year$temp_mean_Day_t2_above_median[trial_data_year$year==2021] = ifelse(trial_data_year$temp_mean_Day_t2[trial_data_year$year==2021] > median_temp_mean_Day_t2_2021, 1, 0)
trial_data_year$temp_mean_Night_t0_above_median[trial_data_year$year==2021] = ifelse(trial_data_year$temp_mean_Night_t0[trial_data_year$year==2021] > median_temp_mean_Night_t0_2021, 1, 0)
trial_data_year$temp_mean_Night_t1_above_median[trial_data_year$year==2021] = ifelse(trial_data_year$temp_mean_Night_t1[trial_data_year$year==2021] > median_temp_mean_Night_t1_2021, 1, 0)
trial_data_year$temp_mean_Night_t2_above_median[trial_data_year$year==2021] = ifelse(trial_data_year$temp_mean_Night_t2[trial_data_year$year==2021] > median_temp_mean_Night_t2_2021, 1, 0)
trial_data_year$EVI_t1_above_median[trial_data_year$year==2021] = ifelse(trial_data_year$EVI_t1[trial_data_year$year==2021] > median_EVI_t1_2021, 1, 0)
trial_data_year$EVI_t2_above_median[trial_data_year$year==2021] = ifelse(trial_data_year$EVI_t2[trial_data_year$year==2021] > median_EVI_t2_2021, 1, 0)
trial_data_year$sw_t0_above_median[trial_data_year$year==2021] = ifelse(trial_data_year$sw_t0[trial_data_year$year==2021] > median_sw_t0_2021, 1, 0)
trial_data_year$sw_t1_above_median[trial_data_year$year==2021] = ifelse(trial_data_year$sw_t1[trial_data_year$year==2021] > median_sw_t1_2021, 1, 0)
trial_data_year$sw_t2_above_median[trial_data_year$year==2021] = ifelse(trial_data_year$sw_t2[trial_data_year$year==2021] > median_sw_t2_2021, 1, 0)
trial_data_year$pop_density_above_median[trial_data_year$year==2021] = ifelse(trial_data_year$pop_density[trial_data_year$year==2021] > median_pop_density_2021, 1, 0)
trial_data_year$nighttimelight_above_median[trial_data_year$year==2021] = ifelse(trial_data_year$nighttime_light[trial_data_year$year==2021] > median_nighttime_light_2021, 1, 0)

trial_data_year$precip_min_t1_above_median[trial_data_year$year==2022] = ifelse(trial_data_year$precip_min_t1[trial_data_year$year==2022] > median_precip_min_t1_2022, 1, 0)
trial_data_year$precip_mean_t1_above_median[trial_data_year$year==2022] = ifelse(trial_data_year$precip_mean_t1[trial_data_year$year==2022] > median_precip_mean_t1_2022, 1, 0)
trial_data_year$precip_max_t1_above_median[trial_data_year$year==2022] = ifelse(trial_data_year$precip_max_t1[trial_data_year$year==2022] > median_precip_max_t1_2022, 1, 0)
trial_data_year$precip_min_t2_above_median[trial_data_year$year==2022] = ifelse(trial_data_year$precip_min_t2[trial_data_year$year==2022] > median_precip_min_t2_2022, 1, 0)
trial_data_year$precip_mean_t2_above_median[trial_data_year$year==2022] = ifelse(trial_data_year$precip_mean_t2[trial_data_year$year==2022] > median_precip_mean_t2_2022, 1, 0)
trial_data_year$precip_max_t2_above_median[trial_data_year$year==2022] = ifelse(trial_data_year$precip_max_t2[trial_data_year$year==2022] > median_precip_max_t2_2022, 1, 0)
trial_data_year$temp_mean_Day_t0_above_median[trial_data_year$year==2022] = ifelse(trial_data_year$temp_mean_Day_t0[trial_data_year$year==2022] > median_temp_mean_Day_t0_2022, 1, 0)
trial_data_year$temp_mean_Day_t1_above_median[trial_data_year$year==2022] = ifelse(trial_data_year$temp_mean_Day_t1[trial_data_year$year==2022] > median_temp_mean_Day_t1_2022, 1, 0)
trial_data_year$temp_mean_Day_t2_above_median[trial_data_year$year==2022] = ifelse(trial_data_year$temp_mean_Day_t2[trial_data_year$year==2022] > median_temp_mean_Day_t2_2022, 1, 0)
trial_data_year$temp_mean_Night_t0_above_median[trial_data_year$year==2022] = ifelse(trial_data_year$temp_mean_Night_t0[trial_data_year$year==2022] > median_temp_mean_Night_t0_2022, 1, 0)
trial_data_year$temp_mean_Night_t1_above_median[trial_data_year$year==2022] = ifelse(trial_data_year$temp_mean_Night_t1[trial_data_year$year==2022] > median_temp_mean_Night_t1_2022, 1, 0)
trial_data_year$temp_mean_Night_t2_above_median[trial_data_year$year==2022] = ifelse(trial_data_year$temp_mean_Night_t2[trial_data_year$year==2022] > median_temp_mean_Night_t2_2022, 1, 0)
trial_data_year$EVI_t1_above_median[trial_data_year$year==2022] = ifelse(trial_data_year$EVI_t1[trial_data_year$year==2022] > median_EVI_t1_2022, 1, 0)
trial_data_year$EVI_t2_above_median[trial_data_year$year==2022] = ifelse(trial_data_year$EVI_t2[trial_data_year$year==2022] > median_EVI_t2_2022, 1, 0)
trial_data_year$sw_t0_above_median[trial_data_year$year==2022] = ifelse(trial_data_year$sw_t0[trial_data_year$year==2022] > median_sw_t0_2022, 1, 0)
trial_data_year$sw_t1_above_median[trial_data_year$year==2022] = ifelse(trial_data_year$sw_t1[trial_data_year$year==2022] > median_sw_t1_2022, 1, 0)
trial_data_year$sw_t2_above_median[trial_data_year$year==2022] = ifelse(trial_data_year$sw_t2[trial_data_year$year==2022] > median_sw_t2_2022, 1, 0)
trial_data_year$pop_density_above_median[trial_data_year$year==2022] = ifelse(trial_data_year$pop_density[trial_data_year$year==2022] > median_pop_density_2022, 1, 0)
trial_data_year$nighttimelight_above_median[trial_data_year$year==2022] = ifelse(trial_data_year$nighttime_light[trial_data_year$year==2022] > median_nighttime_light_2022, 1, 0)

write.csv(trial_data_year, paste0(data_path, "trial-data-EM-yearly.csv"),
          row.names = FALSE)

