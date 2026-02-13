############################################################
# Senegal MDA transportability

# Map transported estimates, 2021

# Model diagnostics
# Appendix 17, Figures 1-3
############################################################

library(ggplot2)
library(sf)
library(RColorBrewer)
library(ggpattern)
library(purrr)
rm(list=ls())
source(paste0(here::here(), "/0-config.R"))

# load transportability results
transported_DR2_estimate_GID4 <- readRDS(paste0(results_path,"DR2_estimate_GID4.RDS")) %>%
  rename(GID_4 = label)

# read in SMC shape file ---------------------------------------------------
SMC_shape <- sf::st_read(paste0(data_path, "Shape file/SEN_SMC_regions.shp"))

# Visualize GID2 results on map, DR2 --------------------------------
Senegal_lng = -13.82353
Senegal_lat = 14.5

# load trial data ----------------------------------------------------------
d <- readRDS(paste0(data_path, "analysis-data-all-monthly.RDS"))

# Senegal adm2 names
S4_names <- d %>%
  dplyr::select(GID_4, NAME_4) %>% distinct()

# read in Senegal shape file ---------------------------------------------------
SEN_Adm_4 <- readRDS(paste0(here::here(),"/gadm36_SEN_4_sp.rds"))
SEN_Adm_4_sf = st_as_sf(SEN_Adm_4)

# national park shape file
# source: https://www.protectedplanet.net/2580
park <- sf::st_read(paste0(data_path, "Shape file/National park/WDPA_WDOECM_Aug2025_Public_2580_shp-polygons.shp"))

results_shapefile <- merge(SEN_Adm_4_sf, transported_DR2_estimate_GID4,
                           by = "GID_4", all.X = T, all.Y = T)

dgid4 <- d %>%
  filter(SMC_area==1) %>%
  group_by(GID_4) %>%
  summarise(pop_density = mean(pop_density)) %>%
  mutate(drop = ifelse(pop_density>152, 1, 0))

dropped_gid = dgid4$GID_4[dgid4$drop==1]
results_shapefile = results_shapefile[!results_shapefile$GID_4 %in% dropped_gid,]

# read in trial village locations
trial_data_raw <- read_excel(trial_data1_path) %>%
  dplyr::select(Village, village.lat, village.long) %>%
  distinct()

trial_data_points <- trial_data_raw %>%
  st_as_sf(coords = c("village.long", "village.lat"), crs = 4326)

# histograms of area under the curve & brier score --------------------------------------------
hist_AUC <- ggplot(transported_DR2_estimate_GID4, aes(x=AUC_Smod) ) +
  geom_histogram(binwidth=0.02, fill="#8b4db0", color="black", alpha=1) +
  labs(
    title = "a)",
    x = "Area Under the Curve (AUC)",
    y = "Count") +
  theme_minimal() +
  theme(panel.grid.major = element_blank(), panel.background = element_blank())

hist_brier <- ggplot(transported_DR2_estimate_GID4, aes(x=Brier_Smod) ) +
  geom_histogram(binwidth=0.0001, fill="#149696", color="black", alpha=1) +
  labs(
    title = "b)",
    x = "Brier Score",
    y = "Count") +
  theme_minimal() +
  theme(panel.grid.major = element_blank(), panel.background = element_blank())

combined_hist <- grid.arrange(hist_AUC, hist_brier, ncol=2)

ggsave(combined_hist, filename = paste0(figure_path, "/plot-Smod-diagnostics-hist.pdf"),
       width = 6, height = 3)


# scatter plot of area under the curve & brier score --------------------------------------------
plot_AUC <- ggplot(transported_DR2_estimate_GID4, aes(x = ncov_Smod, y=AUC_Smod) ) +
  geom_point(fill="#8b4db0", color="black", shape =21, size=3, alpha=0.5) +
  labs(
    title = "a)",
    y = "Area Under the Curve (AUC)",
    x = "Number of covariates retained in elastic net model") +
  theme_bw()

plot_brier <- ggplot(transported_DR2_estimate_GID4, aes(x = ncov_Smod, y=Brier_Smod) ) +
  geom_point(fill="#149696", color="black", shape =21, size=3, alpha=0.5) +
  labs(
    title = "b)",
    y = "Brier Score",
    x = "Number of covariates retained in elastic net model") +
  theme_bw()

combined_plot <- grid.arrange(plot_AUC, plot_brier, ncol=2)

ggsave(combined_plot, filename = paste0(figure_path, "/plot-Smod-diagnostics-plot.pdf"),
       width = 8.5, height = 3)


# map of area under the curve --------------------------------------------
AUC_map <- ggplot() +
  # Senegal map
  geom_sf(data = SEN_Adm_4_sf, fill = "white",color = "black", size = 0.1) +

  # Transported effects
  geom_sf(data = results_shapefile, aes(fill = AUC_Smod), color = "black", size = 0.1) +

  # areas with high population density
  geom_sf(data = SEN_Adm_4_sf %>% filter(GID_4 %in% dropped_gid), fill = "#47443f", color = "black") +

  # national park
  geom_sf(data = park, fill="#6e492c", color = "black", size = 0.1)  +

  # Village locations
  geom_sf(data = trial_data_points, color = "black", size = 1) +

  scale_fill_gradientn(
    name = "Area Under the Curve",
    colors = c("#eed9fa",  "#7704bd"),
    # values = scales::rescale(c(0.5, 1)),
    na.value = "#8f8e8d",
    limits = c(0.5, 1),
    breaks = seq(0.5, 1, by = 0.10),
    labels = c("0.5", "0.6", "0.7", "0.8", "0.9", "1"),
    oob = scales::squish
  ) +

  # Adjust the map extent to fit the data closely
  coord_sf(expand = FALSE) +
  ggtitle("a)") +

  # Themes and labels
  theme_minimal() +
  theme(
    plot.title = element_text(size = 25),
    axis.text = element_blank(),
    legend.position = "bottom",
    panel.grid.major = element_blank(),
    panel.background = element_blank(),
    plot.margin = margin(0, 0.5, 0, 0.5, "cm"),

    # Increase legend size and font size
    legend.key.width = unit(2, "cm"),  # Increase legend key width
    legend.key.height = unit(1, "cm"),  # Increase legend key height
    legend.title = element_text(size = 16, face = "bold"),  # Increase legend title font size
    legend.text = element_text(size = 12),  # Increase legend text font size
    legend.box.margin = margin(t = 10, r = 0, b = 10, l = 0),  # Add some margin around the legend
    legend.spacing.x = unit(0.5, "cm")  # Increase spacing between legend items
  ) +
  labs(x = NULL, y = NULL) +

  # Adjust the legend layout
  guides(fill = guide_colorbar(
    barwidth = 20,  # Increase the width of the color bar
    barheight = 1,  # Adjust the height of the color bar
    title.position = "top",
    title.hjust = 0.5,
    label.position = "bottom"
  ))
AUC_map

# map of Brier score --------------------------------------------
brier_map <- ggplot() +
  # Senegal map
  geom_sf(data = SEN_Adm_4_sf, fill = "white",color = "black", size = 0.1) +

  # Transported effects
  geom_sf(data = results_shapefile, aes(fill = Brier_Smod), color = "black", size = 0.1) +

  # areas with high population density
  geom_sf(data = SEN_Adm_4_sf %>% filter(GID_4 %in% dropped_gid), fill = "#47443f", color = "black") +

  # national park
  geom_sf(data = park, fill="#6e492c", color = "black", size = 0.1)  +

  # Village locations
  geom_sf(data = trial_data_points, color = "black", size = 1) +

  scale_fill_gradientn(
    name = "Brier Score",
    colors = c("#d5ebeb",  "#146363"),
    na.value = "#8f8e8d",
    breaks = seq(0.015, 0.016, by = 0.00025),
    labels = c("0.0150", "0.01525", "0.0155", "0.01575", "0.0160"),
    oob = scales::squish
  ) +

  # Adjust the map extent to fit the data closely
  coord_sf(expand = FALSE) +
  ggtitle("b)") +

  # Themes and labels
  theme_minimal() +
  theme(
    plot.title = element_text(size = 25),
    axis.text = element_blank(),
    legend.position = "bottom",
    panel.grid.major = element_blank(),
    panel.background = element_blank(),
    plot.margin = margin(0, 0.5, 0, 0.5, "cm"),

    # Increase legend size and font size
    legend.key.width = unit(2, "cm"),  # Increase legend key width
    legend.key.height = unit(1, "cm"),  # Increase legend key height
    legend.title = element_text(size = 16, face = "bold"),  # Increase legend title font size
    legend.text = element_text(size = 12),  # Increase legend text font size
    legend.box.margin = margin(t = 10, r = 0, b = 10, l = 0),  # Add some margin around the legend
    legend.spacing.x = unit(0.5, "cm")  # Increase spacing between legend items
  ) +
  labs(x = NULL, y = NULL) +

  # Adjust the legend layout
  guides(fill = guide_colorbar(
    barwidth = 20,  # Increase the width of the color bar
    barheight = 1,  # Adjust the height of the color bar
    title.position = "top",
    title.hjust = 0.5,
    label.position = "bottom"
  ))
brier_map

combined_map <- grid.arrange(AUC_map, brier_map, ncol=2)


ggsave(combined_map, filename = paste0(figure_path, "/plot-Smod-diagnostics-map.pdf"),
       width = 10, height = 5)

