###################################################
# Senegal MDA transportability analysis
# Map of convex hull around trial clusters
# In which validation analysis was performed

# Appendix 13
###################################################
rm(list=ls())
source(paste0(here::here(), "/0-config.R"))
library(sf)
library(sp)
#library(ggnewscale)
library(cowplot)

## create trial site polygon -----------------------------------
# read in trial data
trial_data_raw <- read_excel(trial_data_path) %>%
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

## create map -------------------------------------------------------------
SMC_shape <- sf::st_read(paste0(data_path, "Shape file/SEN_SMC_regions.shp"))
SEN_Adm_4 <- readRDS(paste0(data_path,"SEN_Adm_4.RDS"))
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

plot_validation <- ggplot() +
  # Add Senegal base map using SMC_shape
  geom_sf(data = SEN_Adm_4_sf, fill = "#e6e3df", color = "#7d7c7c") +

  # Add the hull polygon
  geom_sf(data = trial_data_hull, fill = "#35a138", alpha = 0.3, color = "black", size = 1) +

  # Add the point markers
  geom_sf(data = trial_data_points, color = "#646664", size = 1) +

  # Add labels for the four areas
  geom_sf_text(data = label_sf, aes(label = NAME_4),
               color = "black", fontface = "bold", size = 4,
               check_overlap = TRUE) +


  # Set the coordinate system to match SMC_shape's
  coord_sf(crs = st_crs(SMC_shape)) +

  # Set the map extent to focus on the area of interest
  # You may need to adjust these values to fit your data
  coord_sf(xlim = c(min(st_coordinates(trial_data_hull)[,1]) - 0.25,
                    max(st_coordinates(trial_data_hull)[,1]) + 0.25),
           ylim = c(min(st_coordinates(trial_data_hull)[,2]) - 0.25,
                    max(st_coordinates(trial_data_hull)[,2]) + 0.1)) +

  # Customize the theme
  theme_minimal() +
  theme(axis.text = element_blank(),
        axis.title = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        plot.margin = margin(10, 10, 10, 10))

ggsave(plot_validation, filename = paste0(figure_path, "plot-validation-area.pdf"), width = 4, height = 4)


