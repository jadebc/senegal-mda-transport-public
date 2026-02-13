###################################################
# Senegal MDA transportability analysis
# Figure showing maps of effect measure modifiers

# Figure 3
###################################################

rm(list=ls())
source(paste0(here::here(), "/0-config.R"))
library(sf)
library(sp)
library(cowplot)

# read and clean data ---------------------------------------------------------
merged_data <- readRDS(paste0(data_path, "analysis-data-all-monthly.RDS")) %>%
  filter(year %in% c(2021, 2022) & month %in% c(7:12))  %>%
  mutate(age_u10 = case_when(
    S==1 ~ (avgpop_under10_2021/avgpop_2021)*100,
    S==0 ~ age_under_5_percent + age_5_to_9_percent
  ))

SEN_Adm_4 <- readRDS(paste0(data_path, "SEN_Adm_4.RDS"))

merged_data_gid4 = merged_data %>%  group_by(GID_4) %>%
  summarise(malaria_prevalence = mean(malaria_prevalence, na.rm=T),
            pop_density = mean(pop_density, na.rm=T),
            precip_mean_t1 = mean(precip_mean_t1, na.rm=T),
            precip_min_t1 = mean(precip_min_t1, na.rm=T),
            precip_max_t1 = mean(precip_max_t1, na.rm=T),
            EVI_t1 = mean(EVI_t1, na.rm=T),
            temp_mean_Day_t0 = mean(temp_mean_Day_t0, na.rm=T),
            temp_mean_Night_t0 = mean(temp_mean_Night_t0, na.rm=T),
            nighttime_light = mean((nighttime_light), na.rm=T),
            log_nighttime_light = mean(log(nighttime_light), na.rm=T),
            age_u10 = mean(age_u10, na.rm =T),
            hf_walk_time = mean(hf_walk_time_mean, na.rm=T),
            hf_moto_time = mean(hf_motorized_time_mean, na.rm=T)
  ) %>%
  mutate(log_pop_density = log(pop_density))
modifiers_shp <- merge(SEN_Adm_4, merged_data_gid4, by = "GID_4", sort = FALSE)

# Convert SpatialPolygonsDataFrame to sf object
modifiers_sf <- st_as_sf(modifiers_shp)

# Make study plot --------------------------------------------------------------
## SMC areas
SMC_shape <- sf::st_read(paste0(data_path, "Shape file/SEN_SMC_regions.shp"))
SMC_GID2 <- unique(SMC_shape$ADM2_FR)
SMC_GID2[SMC_GID2 == "Médina-Yorofoula"] = "Médina Yoro Foula"
SMC_GID2[SMC_GID2 == "Koumpentoum"] = "Koupentoum"

## study villages
data_sf <- sf::st_as_sf(merged_data %>% filter(!is.na(village.lat)),
                        coords = c("village.long", "village.lat"), crs = 4326)

modifiers_sf <- modifiers_sf %>%
  mutate(is_smc = NAME_2 %in% SMC_GID2)

plot_study <- ggplot() +
  geom_sf(data = modifiers_sf, fill = NA, color = "#515152") +
  geom_sf(data = modifiers_sf, aes(fill = is_smc), color = "#515152") +
  geom_point(
    data = merged_data,
    aes(x = village.long, y = village.lat, shape = "Trial village clusters"),
    size = 1, col= "#426e4d"
  ) +
  scale_fill_manual(
    values = c("TRUE" = "#b8aca3", "FALSE" = "#FFFFFFFF"),
    labels = c("TRUE" = "Communes where SMC is implemented"),
    name = "",
    breaks = c("TRUE")
  ) +
  scale_shape_manual(
    values = c("Trial village clusters" = 16),  # 16 is a filled circle
    name = ""
  ) +
  guides(
    fill = guide_legend(order = 1, override.aes = list(shape = NA)),
    shape = guide_legend(order = 2, override.aes = list(fill = NA, color = "#426e4d"))
  ) +
  theme_minimal() +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    plot.margin = margin(5, 5, 5, 5),
    legend.key.width = unit(1, "cm"),
    legend.key.height = unit(0.2, "cm"),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.margin = margin(0, 0, 0, 0),
    legend.spacing.y = unit(0, "mm"),
    legend.box.spacing = unit(0, "mm"),
    legend.justification = "left",
    legend.box.just = "left",
    legend.text = element_text(size = 10),
    legend.text.align = 0,  # 0 means left alignment
    legend.title.align = 0  # 0 means left alignment
  )

## create trial site polygon -----------------------------------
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

  # Add the point markers
  geom_sf(data = trial_data_points, color = "#426e4d", size = 1) +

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
        plot.margin = margin(15, 15, 15, 15))

# make malaria plot ------------------------------------------------------------
plot_malaria <- ggplot() +
  geom_sf(data = modifiers_sf, aes(fill = malaria_prevalence), color = NA) +
  theme_minimal() +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.margin = margin(0, 0, 0, 0),
    legend.title = element_text(size = 10),
    legend.title.position = "top",
    legend.key.width = unit(1, "cm"),
    legend.key.height = unit(0.2, "cm"),
    plot.margin = margin(25, 10, 5, 10)
  ) +
  coord_sf(expand = FALSE, datum = NA) +
  guides(fill = guide_colorbar(
    title.position = "top",
    label.theme = element_text(angle = 45, hjust = 1, size = 8),
    barwidth = unit(4, "cm"),
    barheight = unit(0.2, "cm"),
    ticks.linewidth = 0.5
  )) +
  scale_fill_viridis_c(option = "inferno",
                       direction = -1,
                       begin = 0.3,
                       name = expression(italic("Pf") * " parasite prevalence"))

top_panel <- plot_grid(plot_study, plot_validation, plot_malaria,
                       nrow = 1, ncol = 3, rel_heights = c(1, 0.9, 1),
                       rel_widths = c(1, 0.9, 1), labels = c("a)", "b)", "c)"))

# make covariate plots --------------------
## Function to create individual plots with increased right margin
create_plot <- function(data, fill_var, legend_position = "bottom") {
  plot <- ggplot(data = data) +
    geom_sf(aes(fill = !!sym(fill_var)), color = NA) +
    theme_minimal() +
    theme(
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_blank(),
      panel.grid = element_blank(),
      legend.position = legend_position,
      legend.direction = "horizontal",
      legend.box = "horizontal",
      legend.margin = margin(t = 0, b = 0),
      legend.title = element_text(size = 10),
      legend.title.position = "top",
      legend.key.width = unit(1, "cm"),
      legend.key.height = unit(0.2, "cm"),
      plot.margin = margin(0.5, 0.5, 0.5, 0.5, "pt")
    ) +
    coord_sf(expand = FALSE, datum = NA) +
    guides(fill = guide_colorbar(
      title.position = "top",
      label.theme = element_text(angle = 45, hjust = 1, size = 8),
      barwidth = unit(4, "cm"),
      barheight = unit(0.2, "cm"),
      ticks.linewidth = 0.5
    ))

  return(plot)
}

plot_age <- create_plot(modifiers_sf, "age_u10") +
  scale_fill_gradientn(
    colors = c("#f7c1f4", "#f08be9", "#b52dad", "#963390", "#5e245a"),
    values = scales::rescale(c(28, 36, 41, 42, 44)),
    limits = c(min(modifiers_sf$age_u10), max(modifiers_sf$age_u10)),
    guide = "colorbar",
    name = "% population\nage < 10 years"
  )
c("#f1c1f7", "#e68bf0", "#a92db5", "#8533a6", "#52245e")

c("#E8C5D4", "#B87B9B", "#735B6B", "#523C4A", "#35242E")
colors = c("#D4C5E8", "#9B7BB8", "#6B5B73", "#4A3C52", "#2E2435")
plot_pd <- create_plot(data = modifiers_sf,
                       fill_var = "log_pop_density") +
  scale_fill_gradientn(
    colors = c("#e6c8f7", "#d195f2", "#9d4bc7", "#7a3ba3", "#4a2863"),
    values = scales::rescale(seq_along(c("#e6c8f7", "#d195f2", "#9d4bc7", "#7a3ba3", "#4a2863"))),
    guide = "colorbar",
    name = expression(atop("log(Population density)", paste("(per 100", m^2, ")                  ")))
  )

plot_temp <- create_plot(modifiers_sf, "temp_mean_Day_t0") +
  scale_fill_gradientn(
    colors = c("#FFFF00", "#FFD700", "#FFA500", "#FF4500", "#FF0000"),
    values = scales::rescale(c(28, 36, 41, 42, 44)),
    limits = c(min(modifiers_sf$temp_mean_Day_t0), max(modifiers_sf$temp_mean_Day_t0)),
    guide = "colorbar",
    name = "Mean daytime\ntemperature (C)"
  )



plot_precip <- create_plot(data = modifiers_sf,
                           fill_var = "precip_mean_t1") +
  scale_fill_gradientn(
    colors = c("#E6F3FF", "#B3D9FF", "#4DA6FF", "#0066CC", "#003366"),
    values = scales::rescale(seq_along(c("#E6F3FF", "#B3D9FF", "#4DA6FF", "#0066CC", "#003366"))),
    guide = "colorbar",
    name = "Mean total precipitation\n(mm per month)"
  )

plot_evi <- create_plot(data = modifiers_sf,
                        fill_var = "EVI_t1") +
  scale_fill_gradientn(
    colors = c("#E8F5E9", "#C8E6C9", "#81C784", "#4CAF50", "#2E7D32", "#1B5E20"),
    values = scales::rescale(seq_along(c("#E8F5E9", "#C8E6C9", "#81C784", "#4CAF50", "#2E7D32", "#1B5E20"))),
    guide = guide_colorbar(label.theme = element_text(angle = 45, hjust = 1)),
    name = "    \nMean EVI"
  )


plot_hf_walk_time <- create_plot(data = modifiers_sf,
                               fill_var = "hf_walk_time") +
  scale_fill_gradientn(
    colors = c("#F5E6D3", "#E0C9A6", "#C8AD7F", "#A18D63", "#7A6B4A"),
    values = scales::rescale(seq_along(c("#F5E6D3", "#E0C9A6", "#C8AD7F", "#A18D63", "#7A6B4A"))),
    guide = "colorbar",
    name = "Minutes walking to\nhealthcare facility"
  )


plot_hf_moto_time <- create_plot(data = modifiers_sf,
                            fill_var = "hf_moto_time") +
  scale_fill_gradientn(
    colors = c("#FFFFFF", "#D3D3D3", "#A9A9A9", "#696969", "#333333"),
    values = scales::rescale(seq_along(c("#FFFFFF", "#D3D3D3", "#A9A9A9", "#696969", "#333333"))),
    guide = "colorbar",
    name = "Minutes driving to\nhealthcare facility"
  )


plot_nighttime_light <- create_plot(data = modifiers_sf,
                            fill_var = "log_nighttime_light") +
  scale_fill_gradientn(
    colors =  c("#0A1628", "#2B4C7C", "#5A6B8D", "#A09060", "#F4E76E"),
    values = scales::rescale(seq_along( c("#0A1628", "#2B4C7C", "#5A6B8D", "#A09060", "#F4E76E"))),
    guide = "colorbar",
    name = "log(Nighttime light radiance)"
  )
colors =  c("#0A1628", "#2B4C7C", "#5A6B8D", "#A09060", "#F4E76E")
c("#FFFFFF", "#D3D3D3", "#A9A9A9", "#696969", "#333333")
cov_plot <- plot_grid(plot_temp, plot_precip, plot_evi, plot_nighttime_light,
                      plot_pd, plot_age, plot_hf_moto_time, plot_hf_walk_time,
                      nrow = 2, ncol = 4,
                      rel_widths = c(1, 1, 1, 1),
                      rel_heights = c(1, 1, 1, 1),
                      labels = c("c)", "d)","e)", "f)", "g)","h)","i)","j)"))

# Combine all plots ------------------------------------------------------------
study_cov_map <- plot_grid(top_panel,
                           cov_plot, nrow = 2, ncol = 1,
                           rel_widths = c(1, 1), rel_heights = c(1, 1.2))

ggsave(study_cov_map, filename = paste0( figure_path, "plot-map-covariates.pdf"),
       width = 11, height = 8)


# calculate coefficient of variation to report in text -------------------------

# read and clean data ---------------------------------------------------------
# filter to SMC areas
merged_data <- readRDS(paste0(data_path, "analysis-data-all-monthly.RDS")) %>%
  filter(year %in% c(2021, 2022) & month %in% c(7:12))  %>%
  mutate(age_u10 = case_when(
    S==1 ~ (avgpop_under10_2021/avgpop_2021)*100,
    S==0 ~ age_under_5_percent + age_5_to_9_percent
  ))

merged_data_gid4 = merged_data %>%
  filter(SMC_area==1) %>%
  group_by(GID_4) %>%
  summarise(malaria_prevalence = mean(malaria_prevalence, na.rm=T),
            pop_density = mean(pop_density, na.rm=T),
            precip_mean_t1 = mean(precip_mean_t1, na.rm=T),
            precip_min_t1 = mean(precip_min_t1, na.rm=T),
            precip_max_t1 = mean(precip_max_t1, na.rm=T),
            EVI_t1 = mean(EVI_t1, na.rm=T),
            temp_mean_Day_t0 = mean(temp_mean_Day_t0, na.rm=T),
            temp_mean_Night_t0 = mean(temp_mean_Night_t0, na.rm=T),
            nighttime_light = mean((nighttime_light), na.rm=T),
            log_nighttime_light = mean(log(nighttime_light), na.rm=T),
            age_u10 = mean(age_u10, na.rm =T),
            hf_walk_time = mean(hf_walk_time_mean, na.rm=T),
            hf_moto_time = mean(hf_motorized_time_mean, na.rm=T)
  ) %>%
  mutate(log_pop_density = log(pop_density))

calc_cv <- function(x){
  y <- merged_data_gid4[[x]]
  cv = (sd(y, na.rm=T)/mean(y, na.rm=T))*100
  return(data.frame(
    variable = x,
    cv = cv
  ))
}

var_list <- list("pop_density", "precip_mean_t1", "precip_min_t1",
                 "precip_max_t1", "EVI_t1", "temp_mean_Day_t0", "temp_mean_Night_t0",
                 "age_u10", "nighttime_light", "hf_walk_time", "hf_moto_time")

lapply(var_list, calc_cv) %>% bind_rows() %>% arrange(cv)

