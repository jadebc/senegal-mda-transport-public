############################################################
# Senegal MDA transportability

# Map transported estimates, 2021
# Figure 5
############################################################

library(ggplot2)
library(sf)
library(RColorBrewer)
library(ggpattern)
library(purrr)
rm(list=ls())
source(paste0(here::here(), "/0-config.R"))

# load transportability results
transported_DR2_estimate_GID4 <- readRDS(paste0(results_path,"DR2_estimate_GID4_final.RDS"))

# load bootstrap results
bs = readRDS(paste0(data_path, "/Bootstrap/2021_combined.RDS")) %>%
  rename(lb = reduction_lb_bs,
         ub = reduction_ub_bs)

# load and process propensity score of trial selection -----------------------
# load propensity scores
pS_list <- readRDS(paste0(results_path,"DR2_pS_GID4.RDS"))

# Combine dataframes, filter out NULL or empty elements, and elements with only one row
pS_df <- pS_list %>%
  keep(~!is.null(.x) && nrow(.x) > 0) %>%
  imap_dfr(~mutate(.x, element = .y)) %>%
  group_by(element) %>%
  filter(n() > 1) %>%
  ungroup()

# identify communes with pS <0.75 in any month
low_pS <- filter(pS_df, pS < 0.75) %>%
  dplyr::select(element) %>%
  distinct() %>% pull()

# load trial data ----------------------------------------------------------
d <- readRDS(paste0(data_path, "analysis-data-all-monthly.RDS"))

# read in SMC shape file ---------------------------------------------------
SMC_shape <- sf::st_read(paste0(data_path, "Shape file/SEN_SMC_regions.shp"))

# Visualize GID2 results on map, DR2 --------------------------------
Senegal_lng = -13.82353
Senegal_lat = 14.5

# Senegal adm2 names
S4_names <- d %>%
  dplyr::select(GID_4, NAME_4) %>% distinct()

# Merge with original data to plot
dmerge2 <- d %>% full_join(transported_DR2_estimate_GID4, by = c("GID_4" = "label")) %>%
  # impute trial result for S=1
  mutate(DR2_reduction = ifelse(S==1, 0.52, DR2_reduction))

hist(dmerge2$DR2_reduction)

# read in Senegal shape file ---------------------------------------------------
SEN_Adm_4 <- readRDS(paste0(here::here(),"/gadm36_SEN_4_sp.rds"))
SEN_Adm_4_sf = st_as_sf(SEN_Adm_4)

# national park shape file
# source: https://www.protectedplanet.net/2580
park <- sf::st_read(paste0(data_path, "Shape file/National park/WDPA_WDOECM_Aug2025_Public_2580_shp-polygons.shp"))

# merge results with shape file
plot_df = left_join(transported_DR2_estimate_GID4,
                    bs %>% dplyr::select(label,lb,ub),
                    by="label")  %>%
  # filter out low PS
  mutate(DR2_reduction = ifelse(label %in% low_pS, NA, DR2_reduction)) %>%
  mutate(DR2_signif = ifelse((ub> 0 & lb>0 &
                                !is.na(ub)) |
                               (ub< 0 & lb<0 &
                                  !is.na(ub)) , "Yes", "No")) %>%
  mutate(DR2_signif = ifelse(is.na(ub), "No estimate", DR2_signif)) %>%
  mutate(DR2_signif = ifelse(is.na(lb), "No estimate", DR2_signif)) %>%
  mutate(DR2_signif = ifelse(is.na(DR2_reduction), NA, DR2_signif)) %>%
  mutate(DR2_signif = factor(DR2_signif, levels = c("Yes", "No", "No estimate"))) %>%
  mutate(DR2_CI_width = (ub - lb)/2) %>%
  mutate(DR2_CI_width = ifelse(is.na(DR2_reduction) | is.na(ub) | is.na(lb), NA, DR2_CI_width)) %>%
  rename(GID_4 = label)


results_shapefile <- merge(SEN_Adm_4_sf, plot_df,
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


# map of transported effect estimates --------------------------------------------
results_map <- ggplot() +
  # Senegal map
  geom_sf(data = SEN_Adm_4_sf, fill = "white",color = "black", size = 0.1) +

  # Transported effects
  geom_sf(data = results_shapefile, aes(fill = DR2_reduction*100), color = "black", size = 0.1) +

  # areas with high population density
  geom_sf(data = SEN_Adm_4_sf %>% filter(GID_4 %in% dropped_gid), fill = "#47443f", color = "black") +

  # national park
  geom_sf(data = park, fill="#6e492c", color = "black", size = 0.1)  +

  # Village locations
  geom_sf(data = trial_data_points, color = "black", size = 1) +

  scale_fill_gradientn(
    name = "% Reduction in incidence",
    colors = rev(c("#e1e36b", "#a8c65b", "#5da349", "#3d8a4a","#07868c", "#0d5cd4")),
    values = scales::rescale(c(10, 40, 55, 60, 70)),
    na.value = "#8f8e8d",
    limits = c(10, 70),
    breaks = seq(10, 70, by = 10),
    labels = c("10", "20", "30", "40", "50", "60", "70"),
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
    legend.text = element_text(size = 14),  # Increase legend text font size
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


# map of statistical significance of transported effect estimates --------------------------------------------
results_signif_map <- ggplot() +
  # Senegal map
  geom_sf(data = SEN_Adm_4_sf, fill = "white",color = "black", size = 0.1) +

  # Main map layer
  geom_sf(data = results_shapefile %>% filter(!is.na(DR2_signif)),
          aes(fill = as.factor(DR2_signif)), color = "black", size = 0.1) +

  # Apply the color palette
  scale_fill_manual("Statistical\nSignificance", values = c("#b5894e","#dbc4a4","#e3e1dc")) +

  # national park
  geom_sf(data = park, fill="white", color = "black", size = 0.1)  +

  # Village locations
  geom_sf(data = trial_data_points, color = "black", size = 1) +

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
    legend.key.size = unit(1, "cm"),  # Increase legend key size
    legend.title = element_text(size = 16, face = "bold"),  # Increase legend title font size
    legend.text = element_text(size = 14),  # Increase legend text font size
    legend.box.margin = margin(t = 10, r = 0, b = 10, l = 0),  # Add some margin around the legend
    legend.spacing.y = unit(0.5, "cm")  # Increase spacing between legend items
  ) +
  labs(x = NULL, y = NULL) +

  # Adjust the legend layout
  guides(fill = guide_legend(nrow = 1, byrow = TRUE))

# map of precision of transported effect estimates --------------------------------------------
results_precision_map <- ggplot() +
  # Senegal map
  geom_sf(data = SEN_Adm_4_sf, fill = "white",color = "black", size = 0.1) +

  # Main map layer
  geom_sf(data = results_shapefile,
          aes(fill = DR2_CI_width*100), color = "black", size = 0.1) +

  # national park
  geom_sf(data = park, fill="white", color = "black", size = 0.1)  +

  # Apply the color palette
  scale_fill_gradientn(
    name = "Half of 95% confidence interval width",
    colors = c("#cf86fc", "#2b1a00"),
    values = scales::rescale(c(0, 150)),
    na.value = "white",
    limits = c(0, 150),
    breaks = seq(0, 150, by = 25),
    labels = c("0", "25", "50", "75", "100", "125", "150"),
    oob = scales::squish
  ) +

  # Village locations
  geom_sf(data = trial_data_points, color = "black", size = 1) +

  # Adjust the map extent to fit the data closely
  coord_sf(expand = FALSE) +
  ggtitle("c)") +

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
    legend.text = element_text(size = 14),  # Increase legend text font size
    legend.box.margin = margin(t = 10, r = 0, b = 0, l = 0),  # Add some margin around the legend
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


combined_map <- grid.arrange(results_map, results_signif_map, results_precision_map, ncol=3)


ggsave(combined_map, filename = paste0(figure_path, "/plot-results-map_2021.pdf"),
       width = 15, height = 5)

