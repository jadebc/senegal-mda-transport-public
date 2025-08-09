############################################################
# Senegal spatial data processing
# Extract effect modifiers
# Calculate summary statistics
# in trial villages only
############################################################
library(raster)
library(sf)

rm(list=ls())
source(paste0(here::here(), "/0-config.R"))

# read in trial data
trial_data_raw <- read_excel(trial_data_path) %>%
  dplyr::select(Village, village.lat, village.long) %>%
  distinct()

# Create a matrix of coordinates from trial_data_raw
coords <- as.matrix(trial_data_raw[, c("village.long", "village.lat")])

#prevent using scientific notations
options(scipen = 999)

Senegal_lng = -13.82353
Senegal_lat = 14.5

SEN_Adm_4 <- st_read(paste0(here::here(), "/0-spatial-data-processing/SEN_Adm_4/SEN_Adm_4.shp"))


SEN_Adm4_df <- as.data.frame(SEN_Adm_4)

months = c("2020_07", "2020_08", "2020_09", "2020_10", "2020_11", "2020_12", "2021_01", "2021_02",
           "2021_03", "2021_04", "2021_05", "2021_06", "2021_07", "2021_08",
           "2021_09", "2021_10", "2021_11", "2021_12",

           "2022_01", "2022_02", "2022_03", "2022_04", "2022_05", "2022_06",
           "2022_07", "2022_08", "2022_09", "2022_10", "2022_11", "2022_12")

#----------------------
# extract modifiers
#----------------------

# malaria --------------------------------------------------------------
raster_malaria_prevalence <- raster(paste0(data_path, "Malaria Atlas Project/202206_Global_Pf_Parasite_Rate_SEN_2020.tiff"))
malaria_prevalence_mean <- raster::extract(raster_malaria_prevalence, coords, fun=mean, df=TRUE, na.rm = TRUE)
colnames(malaria_prevalence_mean)[2] <- "malaria_prevalence"
malaria_prevalence_mean$ID = trial_data_raw$Village

raster_malaria_incidence <- raster(paste0(data_path, "Malaria Atlas Project/202206_Global_Pf_Incidence_Rate_SEN_2020.tiff"))
malaria_incidence_mean <- raster::extract(raster_malaria_incidence, coords, fun=mean, df=TRUE, na.rm = TRUE)
colnames(malaria_incidence_mean)[2] <- "malaria_incidence"
malaria_incidence_mean$ID = trial_data_raw$Village

# travel time to healthcare facility --------------------------------------------------------------
raster_hf_walk_time <- raster(paste0(data_path, "Malaria Atlas Project/202001_Global_Walking_Only_Travel_Time_To_Healthcare_SEN.tiff"))
hf_walk_time_mean <- raster::extract(raster_hf_walk_time, coords, fun=mean, df=TRUE, na.rm = TRUE)
colnames(hf_walk_time_mean)[2] <- "hf_walk_time_mean"
hf_walk_time_mean$ID = trial_data_raw$Village

raster_hf_motorized_time <- raster(paste0(data_path, "Malaria Atlas Project/202001_Global_Motorized_Travel_Time_to_Healthcare_SEN.tiff"))
hf_motorized_time_mean <- raster::extract(raster_hf_motorized_time, coords, fun=mean, df=TRUE, na.rm = TRUE)
colnames(hf_motorized_time_mean)[2] <- "hf_motorized_time_mean"
hf_motorized_time_mean$ID = trial_data_raw$Village

# elevation  --------------------------------------------------------------
raster_elevation <- raster(paste0(data_path, "Elevation/sen_srtm_topo_100m.tif"))
elevation_mean <- raster::extract(raster_elevation, coords, fun=mean, df=TRUE, na.rm = TRUE)
colnames(elevation_mean)[2] <- "SEN_elevation"
elevation_mean$ID = trial_data_raw$Village

# population density --------------------------------------------------------------
raster_PD <- raster(paste0(data_path, "Population/sen_pd_2020_1km_UNadj.tif"))
PD_data <- data.frame(ID = trial_data_raw$Village,
                       PD = raster::extract(raster_PD, coords))


# age  --------------------------------------------------------------
age_file_paths = list()
age_percent_list = c("under_5_percent", "5_to_9_percent", "10_to_19_percent", "above_20_percent")
for (age in age_percent_list) {
  age_file_path = paste0(data_path, "Age distribution/Sen_Age_Distribution_Aggregated_2020/", age, ".tif")
  age_file_paths = c(age_file_paths, age_file_path)
}

age_raster_list = lapply(age_file_paths, raster)
SEN_age_stack = stack(age_raster_list)

age_percent_means <- raster::extract(SEN_age_stack, coords, fun=mean, df=TRUE, na.rm = TRUE)
age_percent_means$ID = trial_data_raw$Village
age_percent_means[age_percent_means==0] = NA
age_percent_means = age_percent_means %>% setNames(c("ID", "age_under_5_percent",
                                                     "age_5_to_9_percent", "age_10_to_19_percent",
                                                     "age_above_20_percent"))

# precipitation  --------------------------------------------------------------
rain_file_paths = list()
for (month in months) {
  rain_file_path = paste0(data_path, "Precipitation/senegal_precip_total_", month, ".tif")
  rain_file_paths = c(rain_file_paths, rain_file_path)
}

rain_raster_list = lapply(rain_file_paths, raster)
SEN_rain_stack = stack(rain_raster_list)

precipitation_means <- raster::extract(SEN_rain_stack, coords)
precipitation_means[precipitation_means==0] = NA
precipitation_min <- raster::extract(SEN_rain_stack, coords)
precipitation_max <- raster::extract(SEN_rain_stack, coords)
precipitation_means <- as.data.frame(precipitation_means)
precipitation_min <- as.data.frame(precipitation_min)
precipitation_max <- as.data.frame(precipitation_max)
precipitation_means$ID = trial_data_raw$Village
precipitation_min$ID = trial_data_raw$Village
precipitation_max$ID = trial_data_raw$Village

colnames(precipitation_means) <- gsub("precip", "precip_mean", colnames(precipitation_means))
colnames(precipitation_min) <- gsub("precip", "precip_min", colnames(precipitation_min))
colnames(precipitation_max) <- gsub("precip", "precip_max", colnames(precipitation_max))

# EVI  --------------------------------------------------------------
EVI_file_paths = list()
EVI_names_list <- list()
for (month in months) {
  EVI_file_path <- paste0(data_path, "Enhanced vegetative index/senegal_EVI_mean_", month, ".tif")
  EVI_file_paths <- c(EVI_file_paths, EVI_file_path)
  EVI_names_list <- c(EVI_names_list, paste0("EVI_", month))  # Create dynamic names for each raster
}

EVI_raster_list = lapply(EVI_file_paths, function(fp) {
  rast_brick = brick(fp)
  evi_band = rast_brick[["EVI"]]
  return(evi_band)
})
SEN_EVI_stack = stack(EVI_raster_list)

EVI_means <- raster::extract(SEN_EVI_stack, coords)
EVI_means <- as.data.frame(EVI_means)

colnames(EVI_means) <- EVI_names_list
EVI_means$ID = trial_data_raw$Village
EVI_means[EVI_means==0] = NA


# temperature  --------------------------------------------------------------
# LST processing wrapper func
process_temperature_raster <- function(file_paths, month_list, band_name,
                                       stat_names, ID_col,
                                       label) {
  # Load the rasters, extract the band, and create a stack
  raster_list <- lapply(file_paths, function(fp) {
    rast_brick <- brick(fp)
    band <- rast_brick[[band_name]]
    return(band)
  })
  raster_stack <- stack(raster_list)

  means <- raster::extract(raster_stack, coords)

  stats_df <- data.frame(ID = ID_col,
                         Mean = means)
  stats_df <- stats_df %>%
    mutate(across(-ID, ~ . - 273.15)) %>%
    setNames(c("ID", paste0(label, "_", band_name, "_", month_list)))

  return(stats_df)
}

# Define file paths
monthly_LST_day_mean_file_paths <- paste0(data_path, "Temperature/Mean/senegal_LST_day_", months, ".tif")
monthly_LST_night_mean_file_paths <- paste0(data_path, "Temperature/Mean/senegal_LST_night_", months, ".tif")

monthly_LST_day_mean <- process_temperature_raster(
  file_paths = monthly_LST_day_mean_file_paths,
  band_name = "LST_Day",
  month_list = months,
  stat_names = c("mean"),
  ID_col = trial_data_raw$Village,
  label="mean"
)

monthly_LST_night_mean <- process_temperature_raster(
  file_paths = monthly_LST_night_mean_file_paths,
  band_name = "LST_Night",
  month_list = months,
  stat_names = c("mean"),
  ID_col = trial_data_raw$Village,
  label="mean"
)


# nighttime_lights  --------------------------------------------------------------
nl_means <- data.frame()
for (month in months) {
  print(month)
  raster_nl <- raster::raster(paste0(data_path, "Nighttime lights/", month, ".tif"))
  nl_mean <- raster::extract(raster_nl, coords, fun=mean, df=TRUE, na.rm = TRUE)
  nl_mean$ID <- trial_data_raw$Village
  this_month_df <-  data.frame(nl_mean, month = month)
  colnames(this_month_df)[2] = "nighttime_lights"
  nl_means <- rbind(nl_means, this_month_df)
}
saveRDS(nl_means, paste0(data_path, "Nighttime lights/Processed/nl_means.RDS"))
nl_means <- readRDS(paste0(data_path, "Nighttime lights/Processed/nl_means.RDS"))
nl_means_monthly <- nl_means %>%
  pivot_wider(
    id_cols = ID,
    names_from = month,
    values_from = nighttime_lights,
    names_glue = "nighttime_light_{month}" # Custom column names
  )

# surface water  --------------------------------------------------------------
# add months for 1, 2, 3 month lag for Sept 2020
months = c("2020_06", "2020_07", "2020_08", "2020_09", "2020_10", "2020_11", "2020_12", "2021_01", "2021_02",
           "2021_03", "2021_04", "2021_05", "2021_06", "2021_07", "2021_08",
           "2021_09", "2021_10", "2021_11", "2021_12")
surface_water_means <- data.frame()

# create 1 km radius around each village centroid
# extract percentage within that radius instead of getting
# single presence/absence value at village center
library(sf)
points_sf <- st_as_sf(trial_data_raw, coords = c("village.long", "village.lat"), crs = 4326)
points_utm <- st_transform(points_sf, crs = 32628)
# Create 1 km buffer around each point
buffered_points <- st_buffer(points_utm, dist = 1000)
buffered_points_wgs84 <- st_transform(buffered_points, crs = 4326)

# Function to calculate the percentage of pixels with value 2
calc_percentage <- function(x, na.rm = TRUE, ...) {
  if (na.rm) x <- x[!is.na(x)]
  non_zero <- sum(x != 0)
  if (non_zero == 0) return(NA)
  return(sum(x == 2) / non_zero * 100)
}

surface_water_percentages <- data.frame()
for (month in months) {
  print(month)
  # load raster file
  raster_sw <- raster::raster(paste0(data_path, "Surface water/", month, ".tif"))

  # extract percentage of area that is surface water
  # sw_percentage <- raster::extract(raster_sw, SEN_Adm_4, fun = calc_percentage, df = TRUE, na.rm = TRUE)
  sw_percentage <- raster::extract(raster_sw, buffered_points_wgs84, fun = calc_percentage, df = TRUE, na.rm = TRUE)

  # Rename the calculated column
  names(sw_percentage)[names(sw_percentage) == "layer"] <- "percentage"

  sw_percentage$ID <- trial_data_raw$Village
  this_month_df <- data.frame(sw_percentage, month = month)
  colnames(this_month_df)[2] = "percentage_water"
  surface_water_percentages <- rbind(surface_water_percentages, this_month_df)
}
surface_water_percentages <- surface_water_percentages %>%
  pivot_wider(names_from = month,
              values_from = percentage_water,
              names_prefix = "sw_")

# data wasn't collected in 2022; impute 2021 values for 2022
surface_water_percentages_2022 <- surface_water_percentages %>%
  mutate(sw_2022_01 = sw_2021_01,
         sw_2022_02 = sw_2021_02,
         sw_2022_03 = sw_2021_03,
         sw_2022_04 = sw_2021_04,
         sw_2022_05 = sw_2021_05,
         sw_2022_06 = sw_2021_06,
         sw_2022_07 = sw_2021_07,
         sw_2022_08 = sw_2021_08,
         sw_2022_09 = sw_2021_09,
         sw_2022_10 = sw_2021_10,
         sw_2022_11 = sw_2021_11,
         sw_2022_12 = sw_2021_12)


# merge all modifiers  --------------------------------------------------------------
df_list <- list(malaria_incidence_mean, PD_data, age_percent_means,
                elevation_mean, hf_walk_time_mean, hf_motorized_time_mean,
                precipitation_min, precipitation_means, precipitation_max,
                monthly_LST_day_mean, monthly_LST_night_mean,
                EVI_means, nl_means_monthly, surface_water_percentages_2022)

trial_data_covs <- merge(trial_data_raw, malaria_prevalence_mean, by.x = "Village", by.y= "ID", sort = FALSE)
trial_data_covs <- Reduce(function(x, y) merge(x, y, by.x = "Village", by.y = "ID", all.x = TRUE, sort = FALSE),
                                  df_list,
                                  init = trial_data_covs)

trial_data_covs <- trial_data_covs %>%
  mutate_if(is.numeric, ~ replace(., is.infinite(.), NA))

trial_data_covs <- trial_data_covs %>%
  mutate_if(is.numeric, ~ replace(., is.nan(.), NA))

saveRDS(trial_data_covs, paste0(data_path, "Full modifiers/trial_clusters_modifiers_full_monthly.RDS"))
write.csv(trial_data_covs, paste0(data_path, "Full modifiers/trial_clusters_modifiers_full_monthly.csv"), row.names = FALSE)



