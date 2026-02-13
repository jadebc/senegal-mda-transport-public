############################################################
# Senegal MDA transportability

# Histograms of characteristics in and out of trial areas
# Includes variables not in transportability analysis

# Appendix 7
############################################################

rm(list=ls())
source(paste0(here::here(), "/0-config.R"))

d = readRDS(paste0(data_path, "analysis-data-all-monthly.RDS")) %>%
  filter(month>=7 & year>2020) %>%
  filter(SMC_area==1) %>%
  mutate(age_u10 = case_when(
    S==1 ~ (avgpop_under10_2021/avgpop_2021)*100,
    S==0 ~ age_under_5_percent + age_5_to_9_percent
  )) %>%
  dplyr::select(GID_4, S, nighttime_light:sw_t2, age_u10)


dgid4 <- d %>%
  group_by(GID_4) %>%
  summarise(pop_density = mean(pop_density)) %>%
  mutate(log_pop_dens = log(pop_density))  %>%
  mutate(drop = ifelse(pop_density>152, 1, 0))

dropped_gid4 = dgid4$GID_4[dgid4$drop==1]


dplot = d %>% filter(!GID_4 %in% dropped_gid4)   %>%
  dplyr::select(-GID_4)  %>%
  pivot_longer(cols = -S) %>%
  mutate(S = ifelse(S==0, "Non-trial commune", "Trial clusters"),
         name_f = case_when(
           name=="nighttime_light" ~ "Nighttime light radiance",
           name=="EVI_t1" ~ "Enhanced vegetation index\n(t-1)",
           name=="EVI_t2" ~ "Enhanced vegetation index\n(t-2)",
           name=="precip_mean_t0" ~ "Mean precipitation\n(t=t)",
           name=="precip_mean_t1" ~ "Mean precipitation\n(t-1)",
           name=="precip_mean_t2" ~ "Mean Precipitation\n(t-2)",
           name=="precip_max_t0" ~ "Max precipitation\n(t=t)",
           name=="precip_max_t1" ~ "Max precipitation\n(t-1)",
           name=="precip_max_t2" ~ "Max precipitation\n(t-2)",
           name=="precip_min_t0" ~ "Min precipitation\n(t=t)",
           name=="precip_min_t1" ~ "Min precipitation\n(t-1)",
           name=="precip_min_t2" ~ "Min precipitation\n(t-2)",
           name=="temp_mean_Day_t0" ~ "Mean temperature\n(day, t=t)",
           name=="temp_mean_Day_t1" ~ "Mean temperature\n(day, t-1)",
           name=="temp_mean_Day_t2" ~ "Mean temperature\n(day, t-2)",
           name=="temp_mean_Night_t0" ~ "Mean temperature\n(night, t=t)",
           name=="temp_mean_Night_t1" ~ "Mean temperature\n(night, t-1)",
           name=="temp_mean_Night_t2" ~ "Mean temperature\n(night, t-2)",
           name=="sw_t0" ~ "Surface water\n(t=t)",
           name=="sw_t1" ~ "Surface water\n(t-1)",
           name=="sw_t2" ~ "Surface water\n(t-2)",
           name=="malaria_incidence" ~ "Malaria incidence",
           name=="malaria_prevalence" ~ "Malaria prevalence",
           name=="age_u10" ~ "% Age <10 years",
           name=="pop_density" ~ "Population density",
           name=="SEN_elevation" ~ "Elevation (m)",
           name=="hf_motorized_time_mean" ~ "Time to health\nfacility (motorized)",
           name=="hf_walk_time_mean" ~ "Time to health\nfacility (walk)"
         )) %>%
  mutate(S = factor(S, levels = c("Non-trial commune", "Trial clusters"))) %>%
  filter(!name %in% c("EVI_t2","precip_mean_t2", "precip_max_t2",
                          "precip_min_t2", "temp_mean_Day_t0","temp_mean_Day_t2",
                          "temp_mean_Night_t0","temp_mean_Night_t2","sw_t0","sw_t2",
                      "age_under_5_percent", "age_5_to_9_percent", "age_10_to_19_percent",
                      "age_above_20_percent" )) %>%
  mutate(name_f = factor(name_f, levels = c(
    "% Age <10 years",
    "Min precipitation\n(t-1)","Mean precipitation\n(t-1)","Max precipitation\n(t-1)",
    "Enhanced vegetation index\n(t-1)",
    "Mean temperature\n(day, t-1)","Mean temperature\n(night, t-1)", "Surface water\n(t-1)","Elevation (m)",
    "Malaria incidence","Malaria prevalence","Population density","Nighttime light radiance",
    "Time to health\nfacility (walk)","Time to health\nfacility (motorized)"
  )))



# make histograms
histogram_plot <-ggplot(dplot, aes( y = value)) +
  geom_histogram(aes(fill = as.factor(S)), alpha=0.8, position="identity") +
  scale_fill_manual(values = c("Non-trial commune" = "steelblue", "Trial clusters" = "coral")) +
  coord_flip() +
  facet_wrap(~name_f, scales="free", nrow=6) +
  theme_minimal() +
  xlab("Number of observations") +
  theme(
    legend.position = "bottom",
    legend.title = element_blank(),
    strip.text = element_text(size = 10),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    axis.title.x = element_blank(),
    axis.text.x = element_text(size=7)
  )


ggsave(histogram_plot, filename = paste0(figure_path, "plot-histogram-characteristics.pdf"),
       width = 8, height = 9)

