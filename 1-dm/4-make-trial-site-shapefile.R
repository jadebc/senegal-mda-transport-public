############################################################
# Senegal spatial data processing
# Create convex hull of trial site
# and extract effect modifiers within the site
############################################################
library(raster)
library(sf)

rm(list=ls())
source(paste0(here::here(), "/0-config.R"))

# create trial site polygon -----------------------------------
# read in trial data
trial_data_raw <- read_excel(trial_data1_path) %>%
  dplyr::select(Village, village.lat, village.long) %>%
  distinct()

# create a polygon object that is a convex hull of all lat long coordinates
trial_data_sf <- trial_data_raw %>%
  dplyr::select(village.lat, village.long) %>%
  st_as_sf(coords = c("village.long", "village.lat"), crs = 4326) %>%
  st_make_valid() %>%
  st_convex_hull()


# create a point sf object
trial_data_points <- trial_data_raw %>%
  st_as_sf(coords = c("village.long", "village.lat"), crs = 4326)

# create a polygon object that is a convex hull of all lat long coordinates
trial_data_hull <- trial_data_points %>%
  st_union() %>%
  st_convex_hull()

# create map -------------------------------------------------------------
SMC_shape <- sf::st_read(paste0(shapefile_path, "SEN_SMC_regions.shp"))
SEN_Adm_4 <- readRDS(paste0(shapefile_path,"SEN_Adm_4.RDS"))
SEN_Adm_4_sf = st_as_sf(SEN_Adm_4)

# Create a data frame for the labels
label_data <- data.frame(
  GID_4 = c("SEN.12.4.1.1_1", "SEN.12.4.1.2_1", "SEN.12.4.3.2_1", "SEN.12.4.3.3_1"),
  NAME_4 = c("Koussanar", "Sinthiou Maleme", "Missirah", "Netteboulou")
)

# Join the label data with the SEN_Adm_4_sf to get the geometries
label_sf <- SEN_Adm_4_sf %>%
  filter(GID_4 %in% label_data$GID_4) %>%
  left_join(label_data, by = c("GID_4", "NAME_4"))

trial_data_hull_sp <- as(trial_data_hull, "Spatial")

# merge in covariates -----------------------------------

months = c("2020_07", "2020_08", "2020_09", "2020_10", "2020_11", "2020_12", "2021_01", "2021_02",
           "2021_03", "2021_04", "2021_05", "2021_06", "2021_07", "2021_08",
           "2021_09", "2021_10", "2021_11", "2021_12",

           "2022_01", "2022_02", "2022_03", "2022_04", "2022_05", "2022_06",
           "2022_07", "2022_08", "2022_09", "2022_10", "2022_11", "2022_12")



#----------------------
# extract modifiers
#----------------------
# population density --------------------------------------------------------------
raster_PD <- raster(paste0(data_path, "Population/sen_pd_2020_1km_UNadj.tif"))
PD_mean <- raster::extract(raster_PD, trial_data_hull_sp, fun=mean, df=TRUE, na.rm = TRUE)
colnames(PD_mean)[2] <- "pop_density"


# age  --------------------------------------------------------------
age_file_paths = list()
age_percent_list = c("under_5_percent", "5_to_9_percent", "10_to_19_percent", "above_20_percent")
for (age in age_percent_list) {
  age_file_path = paste0(data_path, "Age distribution/Sen_Age_Distribution_Aggregated_2020/", age, ".tif")
  age_file_paths = c(age_file_paths, age_file_path)
}

age_raster_list = lapply(age_file_paths, raster)
SEN_age_stack = stack(age_raster_list)

age_percent_means <- raster::extract(SEN_age_stack, trial_data_hull_sp, fun=mean, df=TRUE, na.rm = TRUE)
age_percent_means$ID = 1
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

precipitation_means <- raster::extract(SEN_rain_stack, trial_data_hull_sp, fun=mean, df=TRUE, na.rm = TRUE)
precipitation_means[precipitation_means==0] = NA
precipitation_min <- raster::extract(SEN_rain_stack, trial_data_hull_sp, fun=min, df=TRUE, na.rm = TRUE)
precipitation_max <- raster::extract(SEN_rain_stack, trial_data_hull_sp, fun=max, df=TRUE, na.rm = TRUE)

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

EVI_means <- raster::extract(SEN_EVI_stack, trial_data_hull_sp, fun=mean, df=TRUE, na.rm = TRUE)

colnames(EVI_means)[2:length(colnames(EVI_means))] <- EVI_names_list
EVI_means[EVI_means==0] = NA


# temperature  --------------------------------------------------------------
# LST processing wrapper func
process_temperature_raster <- function(file_paths, month_list, band_name,
                                       stat_names, adm_shape,
                                       label) {
  # Load the rasters, extract the band, and create a stack
  raster_list <- lapply(file_paths, function(fp) {
    rast_brick <- brick(fp)
    band <- rast_brick[[band_name]]
    return(band)
  })
  raster_stack <- stack(raster_list)

  means <- raster::extract(raster_stack, adm_shape, fun = mean, df = TRUE, na.rm = TRUE)

  stats_df <- data.frame(ID = 1,
                         Mean = means[, -1])
  # Min = mins[, -1],
  # Max = maxs[, -1])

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
  adm_shape = trial_data_hull_sp,
  label="mean"
)

monthly_LST_night_mean <- process_temperature_raster(
  file_paths = monthly_LST_night_mean_file_paths,
  band_name = "LST_Night",
  month_list = months,
  stat_names = c("mean"),
  adm_shape = trial_data_hull_sp,
  label="mean"
)


# merge all modifiers  --------------------------------------------------------------
df_list <- list(age_percent_means, precipitation_min, precipitation_means, precipitation_max,
                monthly_LST_day_mean, monthly_LST_night_mean,
                EVI_means)

trial_hull_modifiers_full <- Reduce(function(x, y) merge(x, y, by = "ID", all.x = TRUE, sort = FALSE),
                                  df_list,
                                  init = PD_mean)

trial_hull_modifiers_full <- trial_hull_modifiers_full %>%
  mutate_if(is.numeric, ~ replace(., is.infinite(.), NA))

trial_hull_modifiers_full <- trial_hull_modifiers_full %>%
  mutate_if(is.numeric, ~ replace(., is.nan(.), NA))

saveRDS(trial_hull_modifiers_full, paste0(data_path, "Full modifiers/trial_hull_modifiers_full_monthly.RDS"))


