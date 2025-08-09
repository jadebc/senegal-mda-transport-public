############################################################
# Senegal spatial data processing
# Extract effect modifiers
# Calculate summary statistics
# in Senegal Administrative Level 4
############################################################

rm(list=ls())
source(paste0(here::here(), "/0-config.R"))

#prevent using scientific notations
options(scipen = 999)

# define months in which to extract data
months = c("2020_07", "2020_08", "2020_09", "2020_10", "2020_11", "2020_12", "2021_01", "2021_02",
           "2021_03", "2021_04", "2021_05", "2021_06", "2021_07", "2021_08",
           "2021_09", "2021_10", "2021_11", "2021_12",

           "2022_01", "2022_02", "2022_03", "2022_04", "2022_05", "2022_06",
           "2022_07", "2022_08", "2022_09", "2022_10", "2022_11", "2022_12")

#----------------------
# read in Senegal Admin Level 4 shape file
#----------------------
SEN_Adm_4 <- st_read(paste0(here::here(), "/0-spatial-data-processing/SEN_Adm_4/SEN_Adm_4.shp"))
SEN_Adm4_df <- as.data.frame(SEN_Adm_4)

#----------------------
# extract modifiers
#----------------------

# malaria --------------------------------------------------------------
raster_malaria_prevalence <- raster(paste0(data_path, "Malaria Atlas Project/202206_Global_Pf_Parasite_Rate_SEN_2020.tiff"))
malaria_prevalence_mean <- raster::extract(raster_malaria_prevalence, SEN_Adm_4, fun=mean, df=TRUE, na.rm = TRUE)
colnames(malaria_prevalence_mean)[2] <- "malaria_prevalence"
malaria_prevalence_mean$ID = SEN_Adm4_df$GID_4
saveRDS(malaria_prevalence_mean, paste0(data_path, "Malaria Atlas Project/Processed/malaria_prevalence_mean.RDS"))
malaria_prevalence_mean <- readRDS(paste0(data_path, "Malaria Atlas Project/Processed/malaria_prevalence_mean.RDS"))

malaria_incidence_mean <- raster::extract(raster_malaria_incidence, SEN_Adm_4, fun=mean, df=TRUE, na.rm = TRUE)
colnames(malaria_incidence_mean)[2] <- "malaria_incidence"
malaria_incidence_mean$ID = SEN_Adm4_df$GID_4
saveRDS(malaria_incidence_mean, paste0(data_path, "Malaria Atlas Project/Processed/malaria_incidence_mean.RDS"))
malaria_incidence_mean <- readRDS(paste0(data_path, "Malaria Atlas Project/Processed/malaria_incidence_mean.RDS"))


# travel time to healthcare facility --------------------------------------------------------------
raster_hf_walk_time <- raster(paste0(data_path, "Malaria Atlas Project/202001_Global_Walking_Only_Travel_Time_To_Healthcare_SEN.tiff"))
hf_walk_time_mean <- raster::extract(raster_hf_walk_time, SEN_Adm_4, fun=mean, df=TRUE, na.rm = TRUE)
colnames(hf_walk_time_mean)[2] <- "hf_walk_time_mean"
hf_walk_time_mean$ID = SEN_Adm4_df$GID_4

raster_hf_motorized_time <- raster(paste0(data_path, "Malaria Atlas Project/202001_Global_Motorized_Travel_Time_to_Healthcare_SEN.tiff"))
hf_motorized_time_mean <- raster::extract(raster_hf_motorized_time, SEN_Adm_4, fun=mean, df=TRUE, na.rm = TRUE)
colnames(hf_motorized_time_mean)[2] <- "hf_motorized_time_mean"
hf_motorized_time_mean$ID = SEN_Adm4_df$GID_4

# population density --------------------------------------------------------------
raster_PD <- raster(paste0(data_path, "Population/sen_pd_2020_1km_UNadj.tif"))
PD_mean <- raster::extract(raster_PD, SEN_Adm_4, fun=mean, df=TRUE, na.rm = TRUE)
colnames(PD_mean)[2] <- "pop_density"
PD_mean$ID = SEN_Adm4_df$GID_4
saveRDS(PD_mean, paste0(data_path, "Population/Processed/PD_mean.RDS"))
PD_mean <- readRDS(paste0(data_path, "Population/Processed/PD_mean.RDS"))


# age  --------------------------------------------------------------
age_file_paths = list()
age_percent_list = c("under_5_percent", "5_to_9_percent", "10_to_19_percent", "above_20_percent")
for (age in age_percent_list) {
  age_file_path = paste0(data_path, "Age distribution/Sen_Age_Distribution_Aggregated_2020/", age, ".tif")
  age_file_paths = c(age_file_paths, age_file_path)
}

age_raster_list = lapply(age_file_paths, raster)
SEN_age_stack = stack(age_raster_list)

age_percent_means <- raster::extract(SEN_age_stack, SEN_Adm_4, fun=mean, df=TRUE, na.rm = TRUE)
age_percent_means$ID = SEN_Adm4_df$GID_4
age_percent_means[age_percent_means==0] = NA
age_percent_means = age_percent_means %>% setNames(c("ID", "age_under_5_percent",
                                                     "age_5_to_9_percent", "age_10_to_19_percent",
                                                     "age_above_20_percent"))
saveRDS(age_percent_means, paste0(data_path, "Age distribution/Processed/age_percent_means.RDS"))
age_percent_means <- readRDS(paste0(data_path, "Age distribution/Processed/age_percent_means.RDS"))


# elevation  --------------------------------------------------------------
raster_elevation <- raster(paste0(data_path, "Elevation/sen_srtm_topo_100m.tif"))
elevation_mean <- raster::extract(raster_elevation, SEN_Adm_4, fun=mean, df=TRUE, na.rm = TRUE)
colnames(elevation_mean)[2] <- "SEN_elevation"
elevation_mean$ID = SEN_Adm4_df$GID_4
saveRDS(elevation_mean, paste0(data_path, "Elevation/Processed/elevation_mean.RDS"))
elevation_mean <- readRDS(paste0(data_path, "Elevation/Processed/elevation_mean.RDS"))


# precipitation  --------------------------------------------------------------
rain_file_paths = list()
for (month in months) {
  rain_file_path = paste0(data_path, "Precipitation/senegal_precip_total_", month, ".tif")
  rain_file_paths = c(rain_file_paths, rain_file_path)
}

rain_raster_list = lapply(rain_file_paths, raster)
SEN_rain_stack = stack(rain_raster_list)

precipitation_means <- raster::extract(SEN_rain_stack, SEN_Adm_4, fun=mean, df=TRUE, na.rm = TRUE)
precipitation_means[precipitation_means==0] = NA
precipitation_min <- raster::extract(SEN_rain_stack, SEN_Adm_4, fun=min, df=TRUE, na.rm = TRUE)
precipitation_max <- raster::extract(SEN_rain_stack, SEN_Adm_4, fun=max, df=TRUE, na.rm = TRUE)
precipitation_means$ID = SEN_Adm4_df$GID_4
precipitation_min$ID = SEN_Adm4_df$GID_4
precipitation_max$ID = SEN_Adm4_df$GID_4

saveRDS(precipitation_means, paste0(data_path, "Precipitation/Processed/precipitation_means.RDS"))
saveRDS(precipitation_min, paste0(data_path, "Precipitation/Processed/precipitation_mins.RDS"))
saveRDS(precipitation_max, paste0(data_path, "Precipitation/Processed/precipitation_maxs.RDS"))
precipitation_means <- readRDS(paste0(data_path, "Precipitation/Processed/precipitation_means.RDS"))
precipitation_min <- readRDS(paste0(data_path, "Precipitation/Processed/precipitation_mins.RDS"))
precipitation_max <- readRDS(paste0(data_path, "Precipitation/Processed/precipitation_maxs.RDS"))


colnames(precipitation_means) <- gsub("precip", "precip_mean", colnames(precipitation_means))
colnames(precipitation_min) <- gsub("precip", "precip_min", colnames(precipitation_min))
colnames(precipitation_max) <- gsub("precip", "precip_max", colnames(precipitation_max))

EVI  --------------------------------------------------------------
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

EVI_means <- raster::extract(SEN_EVI_stack, SEN_Adm_4, fun=mean, df=TRUE, na.rm = TRUE)

colnames(EVI_means)[2:length(colnames(EVI_means))] <- EVI_names_list
EVI_means$ID = SEN_Adm4_df$GID_4
EVI_means[EVI_means==0] = NA

saveRDS(EVI_means, paste0(data_path, "Enhanced vegetative index/Processed/EVI_means.RDS"))
EVI_means <- readRDS(paste0(data_path, "Enhanced vegetative index/Processed/EVI_means.RDS"))


temperature  --------------------------------------------------------------
LST processing wrapper func
process_temperature_raster <- function(file_paths, month_list, band_name,
                                       stat_names, adm_shape, adm_df, ID_col,
                                       label) {
  # Load the rasters, extract the band, and create a stack
  raster_list <- lapply(file_paths, function(fp) {
    rast_brick <- brick(fp)
    band <- rast_brick[[band_name]]
    return(band)
  })
  raster_stack <- stack(raster_list)

  means <- raster::extract(raster_stack, adm_shape, fun = mean, df = TRUE, na.rm = TRUE)

  stats_df <- data.frame(ID = adm_df[[ID_col]],
                         Mean = means[, -1])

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
  adm_shape = SEN_Adm_4,
  adm_df = SEN_Adm4_df,
  ID_col = "GID_4",
  label="mean"
)
saveRDS(monthly_LST_day_mean, paste0(data_path, "Temperature/Mean/Processed/monthly_LST_day_mean.RDS"))
monthly_LST_day_mean <- readRDS(paste0(data_path, "Temperature/Mean/Processed/monthly_LST_day_mean.RDS"))

monthly_LST_night_mean <- process_temperature_raster(
  file_paths = monthly_LST_night_mean_file_paths,
  band_name = "LST_Night",
  month_list = months,
  stat_names = c("mean"),
  adm_shape = SEN_Adm_4,
  adm_df = SEN_Adm4_df,
  ID_col = "GID_4",
  label="mean"
)
saveRDS(monthly_LST_night_mean, paste0(data_path, "Temperature/Mean/Processed/monthly_LST_night_mean.RDS"))
monthly_LST_night_mean <- readRDS(paste0(data_path, "Temperature/Mean/Processed/monthly_LST_night_mean.RDS"))


# nighttime_lights  --------------------------------------------------------------
nl_means <- data.frame()
for (month in months) {
  print(month)
  raster_nl <- raster::raster(paste0(data_path, "Nighttime lights/", month, ".tif"))
  nl_mean <- raster::extract(raster_nl, SEN_Adm_4, fun=mean, df=TRUE, na.rm = TRUE)
  nl_mean$ID <- SEN_Adm4_df$GID_4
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
saveRDS(nl_means_monthly, paste0(data_path, "Nighttime lights/Processed/nl_means_monthly.RDS"))
nl_means_monthly <- readRDS(paste0(data_path, "Nighttime lights/Processed/nl_means_monthly.RDS"))


# surface water  --------------------------------------------------------------
# add months for 1, 2, 3 month lag for Sept 2020
months = c("2020_06", "2020_07", "2020_08", "2020_09", "2020_10", "2020_11", "2020_12", "2021_01", "2021_02",
           "2021_03", "2021_04", "2021_05", "2021_06", "2021_07", "2021_08",
           "2021_09", "2021_10", "2021_11", "2021_12")
surface_water_means <- data.frame()

# Function to calculate the percentage of pixels with value 2
calc_percentage <- function(x, na.rm = TRUE, ...) {
  if (na.rm) x <- x[!is.na(x)]
  non_zero <- sum(x != 0)
  if (non_zero == 0) return(NA)
  return(sum(x == 2) / non_zero * 100)
}

surface_water_percentages <- data.frame()
for (month in months) {
  # load raster file
  raster_sw <- raster::raster(paste0(data_path, "Surface water/", month, ".tif"))

  # extract percentage of area that is surface water
  sw_percentage <- raster::extract(raster_sw, SEN_Adm_4, fun = calc_percentage, df = TRUE, na.rm = TRUE)

  # Rename the calculated column
  names(sw_percentage)[names(sw_percentage) == "layer"] <- "percentage"

  sw_percentage$ID <- SEN_Adm4_df$GID_4
  this_month_df <- data.frame(sw_percentage, month = month)
  colnames(this_month_df)[2] = "percentage_water"
  surface_water_percentages <- rbind(surface_water_percentages, this_month_df)
}
surface_water_percentages <- surface_water_percentages %>%
  pivot_wider(names_from = month,
              values_from = percentage_water,
              names_prefix = "sw_")
saveRDS(surface_water_percentages, paste0(data_path, "Surface water/Processed/surface_water_percentages.RDS"))
surface_water_percentages <- readRDS(paste0(data_path, "Surface water/Processed/surface_water_percentages.RDS"))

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
df_list <- list(malaria_incidence_mean,
                hf_walk_time_mean, hf_motorized_time_mean,
                PD_mean, age_percent_means, elevation_mean,
                precipitation_min, precipitation_means, precipitation_max,
                monthly_LST_day_mean, monthly_LST_night_mean,
                EVI_means, nl_means_monthly, surface_water_percentages_2022)

SEN_Adm4_modifiers_full <- merge(SEN_Adm4_df, malaria_prevalence_mean, by.x = "GID_4", by.y= "ID", sort = FALSE)
SEN_Adm4_modifiers_full <- Reduce(function(x, y) merge(x, y, by.x = "GID_4", by.y = "ID", all.x = TRUE, sort = FALSE),
                                  df_list,
                                  init = SEN_Adm4_modifiers_full)

SEN_Adm4_modifiers_full <- SEN_Adm4_modifiers_full %>%
  mutate_if(is.numeric, ~ replace(., is.infinite(.), NA))

SEN_Adm4_modifiers_full <- SEN_Adm4_modifiers_full %>%
  mutate_if(is.numeric, ~ replace(., is.nan(.), NA))

saveRDS(SEN_Adm4_modifiers_full, paste0(data_path, "Full modifiers/SEN_Adm4_modifiers_full_monthly.RDS"))


# Create SMC-only regions shape file  --------------------------------------------------------------
SEN_Adm_2 <- st_read(paste0(shapefile_path, "sen_admbnd_anat_20240520_ab_shp/sen_admbnda_adm2_anat_20240520.shp"))

ADM1 <- c("Diourbel", "Kaolack", "Touba", "Kolda", "Tambacounda", "Kédougou", "Sédhiou")
SMC_regions <- SEN_Adm_2 %>% filter(ADM1_FR %in% ADM1)
length(unique(SMC_regions$ADM2_FR))

st_write(SMC_regions, paste0(shapefile_path, "SEN_SMC_regions.shp"), append = F)
