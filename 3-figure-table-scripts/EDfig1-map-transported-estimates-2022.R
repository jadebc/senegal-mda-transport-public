############################################################
# Namibia focal intervention trial transportability

# Map transported estimates, 2022
# Extended Data Figure 1
############################################################

library(ggplot2)
library(sf)
library(RColorBrewer)
library(leaflet)
library(purrr)
rm(list=ls())
source(paste0(here::here(), "/0-config.R"))

transported_DR2_estimate_GID4 <- readRDS(paste0(results_path,"DR2_estimate_GID4_2022.RDS"))

# load bootstrap results
bs = readRDS(paste0(data_path, "/Bootstrap/2022_combined.RDS"))

newcolnames <- c(
  "label", "N", "OM", "DR2_1", "DR2_0", "DR2_diff", "DR2_reduction",
  "ncov_Amod", "ncov_Smod", "cov_Amod", "cov_Smod", "coef_Amod",
  "coef_Smod", "ncov_overlapping", "non_overlapping_covs", "ncov_screened",
  "ncov_OM1", "ncov_OM0", "cov_overlapping", "cov_screened", "OM1_covs",
  "OM0_covs", "reduction_median_bs", "reduction_mean_bs", "reduction_lb_bs",
  "reduction_ub_bs"
)

colnames(transported_DR2_estimate_GID4) <-newcolnames

# for some reason it reads in an additional NA column; dropping it
transported_DR2_estimate_GID4 <- transported_DR2_estimate_GID4[,c(1:length(newcolnames))]

# load and process propensity score of trial selection -----------------------
# load propensity scores
pS_list <- readRDS(paste0(results_path,"DR2_pS_2022_GID4.RDS"))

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
S4_names <- d %>% dplyr::select(GID_4, NAME_4) %>% distinct()

# Merge with original data to plot
dmerge2 <- d %>% full_join(transported_DR2_estimate_GID4, by = c("GID_4" = "label")) %>%
  # impute trial result for S=1
  mutate(DR2_reduction = ifelse(S==1, 0.26, DR2_reduction))

hist(dmerge2$DR2_reduction)

# read in Senegal shape file ---------------------------------------------------
SEN_Adm_4 <- readRDS(paste0(data_path,"SEN_Adm_4.RDS"))
SEN_Adm_4_sf = st_as_sf(SEN_Adm_4)

# national park shape file
# source: https://www.protectedplanet.net/2580
park <- sf::st_read(paste0(data_path, "Shape file/National park/WDPA_WDOECM_Aug2025_Public_2580_shp-polygons.shp"))

# merge results with shape file
transported_DR2_estimate_GID4 = transported_DR2_estimate_GID4 %>%
  rename(GID_4=label) %>%
  dplyr::select(-c(reduction_median_bs, reduction_mean_bs,
                   reduction_lb_bs, reduction_ub_bs))

# get full list of GID4s where we tried to transport to
non_study_subregion_IDs_GID4 <- readRDS(paste0(results_path,"non_study_subregion_IDs_GID4.RDS"))

all_GID4_data = left_join(dmerge2 %>% filter(GID_4 %in% non_study_subregion_IDs_GID4) %>% dplyr::select(GID_4) %>% distinct(),
                 transported_DR2_estimate_GID4, by = "GID_4")


plot_df = left_join(all_GID4_data,
                    bs %>% dplyr::select(label,reduction_median_bs,reduction_mean_bs,
                                         reduction_lb_bs,reduction_ub_bs),
                    by=c("GID_4"= "label")) %>%
  # filter out low PS
  mutate(DR2_reduction = ifelse(GID_4 %in% low_pS, NA, DR2_reduction)) %>%
  mutate(DR2_signif = ifelse((reduction_ub_bs> 0 & reduction_lb_bs>0 &
                                !is.na(reduction_ub_bs)) |
                               (reduction_ub_bs< 0 & reduction_lb_bs<0 &
                                  !is.na(reduction_ub_bs)) , "Yes", "No")) %>%
  mutate(DR2_signif = ifelse(is.na(reduction_ub_bs), "No estimate", DR2_signif)) %>%
  mutate(DR2_signif = ifelse(is.na(reduction_lb_bs), "No estimate", DR2_signif)) %>%
  mutate(DR2_signif = ifelse(is.na(DR2_reduction), NA, DR2_signif)) %>%
  mutate(DR2_signif = factor(DR2_signif, levels = c("Yes", "No", "No estimate"))) %>%
  mutate(DR2_CI_width = (reduction_ub_bs - reduction_lb_bs)/2) %>%
  mutate(DR2_CI_width = ifelse(is.na(DR2_reduction) | is.na(reduction_ub_bs) | is.na(reduction_lb_bs), NA, DR2_CI_width))


results_shapefile <- merge(SEN_Adm_4_sf, plot_df,
                           by = "GID_4", all.X = T, all.Y = T)

dgid4 <- d %>%
  filter(SMC_area==1) %>%
  group_by(GID_4) %>%
  summarise(pop_density = mean(pop_density)) %>%
  mutate(log_pop_dens = log(pop_density))  %>%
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

  # areas with high population density
  geom_sf(data = SEN_Adm_4_sf %>% filter(GID_4 %in% dropped_gid), fill = "#47443f", color = "black") +

    # Transported results
  geom_sf(data = results_shapefile, aes(fill = DR2_reduction*100), color = "black", size = 0.1) +

  # national park
  geom_sf(data = park, fill="#6e492c", color = "black", size = 0.1)  +

  # Village locations
  geom_sf(data = trial_data_points, color = "black", size = 1) +

  scale_fill_gradientn(
    name = "% Reduction in incidence",
    colors = rev(c("#07868c", "#0d5cd4","#9edbf0")),
    # colors = rev(c("#07868c", "#0d5cd4","#4815d4","#c415d4")),
    values = scales::rescale(c(-5, 0, 5, 10, 15, 20, 25, 30)),
    na.value = "#8f8e8d",
    limits = c(-5, 30),
    breaks = seq(-5, 30, by = 5),
    labels = seq(-5, 30, by = 5),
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
  scale_fill_manual("Statistical\nSignificance", values = c("Yes" = "#b5894e", "No" = "#dbc4a4","No estimate" = "red")) +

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

  scale_fill_gradientn(
    name = "Half of 95% confidence interval width",
    colors = c("#a65dd4", "#2b1a00"),
    values = scales::rescale(c(0, 150)),
    na.value = "white",
    limits = c(25, 150),
    breaks = seq(25, 150, by = 25),
    labels = c("25", "50", "75", "100", "125", "150"),
    oob = scales::squish
  ) +

  # national park
  geom_sf(data = park, fill="white", color = "black", size = 0.1)  +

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


ggsave(combined_map, filename = paste0(figure_path, "/plot-results-map_2022.pdf"),
       width = 15, height = 5)




