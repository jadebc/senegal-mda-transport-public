############################################################
# Senegal MDA transportability analysis

# Figure/table of covariates for areas that
# weren't included in transportability analysis

# Appendix 6
############################################################

rm(list=ls())
source(paste0(here::here(), "/0-config.R"))
library(sf)
library(purrr)
library(forcats)

# load trial data ----------------------------------------------------------
d <- readRDS(paste0(data_path, "analysis-data-all-monthly.RDS")) %>%
    # # address duplicate names by appending NAME_3 to NAME_4
    # mutate(NAME_4 = ifelse(NAME_4=="Dinguiraye" & NAME_3=="Baba Garage", "Dinguiraye (Baba Garage)", NAME_4)) %>%
    # mutate(NAME_4 = ifelse(NAME_4=="Dinguiraye" & NAME_3=="Niaming", "Dinguiraye (Niaming)", NAME_4)) %>%
    # mutate(NAME_4 = ifelse(NAME_4=="Medina Gounass" & NAME_3=="Bonconto", "Medina Gounass (Bonconto)", NAME_4)) %>%
    # mutate(NAME_4 = ifelse(NAME_4=="Medina Gounass" & NAME_3=="Guediawaye", "Medina Gounass (Guediawaye)", NAME_4)) %>%
    # mutate(NAME_4 = ifelse(NAME_4=="Missirah" & NAME_3=="Missirah", "Missirah", NAME_4)) %>%
    # mutate(NAME_4 = ifelse(NAME_4=="Missirah" & NAME_3=="Ndame", "Missirah (Ndame)", NAME_4)) %>%
    # mutate(NAME_4 = ifelse(NAME_4=="Mlomp" & NAME_3=="Loudia Ouolof", "Mlomp (Loudia Ouolof)", NAME_4)) %>%
    # mutate(NAME_4 = ifelse(NAME_4=="Mlomp" & NAME_3=="Tendouck", "Mlomp (Tendouck)", NAME_4)) %>%
    # mutate(NAME_4 = ifelse(NAME_4=="Patar" & NAME_2=="Diourbel", "Patar (Diourbel)", NAME_4)) %>%
    # mutate(NAME_4 = ifelse(NAME_4=="Patar" & NAME_2=="Fatick", "Patar (Fatick)", NAME_4)) %>%

  filter(year==2021 & month>=7) %>%
  mutate(log_pop_density = log(pop_density),
         log_sw_t0 = log(sw_t0+0.01),
         log_sw_t1 = log(sw_t1+0.01),
         log_sw_t2 = log(sw_t2+0.02)) %>%
  mutate(age_u10 = case_when(
    S==1 ~ (avgpop_under10_2021/avgpop_2021)*100,
    S==0 ~ age_under_5_percent + age_5_to_9_percent
  )) %>%
  filter(SMC_area==1) %>%
  mutate(NAME_4 = ifelse(NAME_4=="Missirah", "Missirah (Diourbel)", NAME_4))

res <- readRDS(paste0(results_path,"DR2_estimate_GID4.RDS")) %>%
  dplyr::select(label:reduction_ub_bs) %>%
  filter(!is.na(DR2_reduction))

notransport <- d %>% filter(!GID_4 %in% res$label)


# calculate standard deviation of covariates --------------------------------
all_data = notransport %>%
  summarise(
    temp_mean_Night_t0_sd = sd(temp_mean_Night_t0, na.rm=T),
    temp_mean_Day_t0_sd = sd(temp_mean_Day_t0, na.rm=T),
    temp_mean_Night_t1_sd = sd(temp_mean_Night_t1, na.rm=T),
    temp_mean_Day_t1_sd = sd(temp_mean_Day_t1, na.rm=T),
    temp_mean_Night_t2_sd = sd(temp_mean_Night_t2, na.rm=T),
    temp_mean_Day_t2_sd = sd(temp_mean_Day_t2, na.rm=T),
    precip_min_t1_sd = sd(precip_min_t1, na.rm=T),
    precip_mean_t1_sd = sd(precip_mean_t1, na.rm=T),
    precip_max_t1_sd = sd(precip_max_t1, na.rm=T),
    precip_min_t2_sd = sd(precip_min_t2, na.rm=T),
    precip_mean_t2_sd = sd(precip_mean_t2, na.rm=T),
    precip_max_t2_sd = sd(precip_max_t2, na.rm=T),
    EVI_t1_sd = sd(EVI_t1, na.rm=T),
    EVI_t2_sd = sd(EVI_t2, na.rm=T),
    log_pop_density_sd = sd(log_pop_density, na.rm=T),
    age_u10 = sd(age_u10, na.rm=T)
  )

# calculate mean of covariates within S and GID 4
s1_data = d %>% filter(S==1) %>%
  group_by(S) %>%
  summarise(
    temp_mean_Night_t0 = mean(temp_mean_Night_t0, na.rm=T),
    temp_mean_Night_t1 = mean(temp_mean_Night_t1, na.rm=T),
    temp_mean_Night_t2 = mean(temp_mean_Night_t2, na.rm=T),
    temp_mean_Day_t0 = mean(temp_mean_Day_t0, na.rm=T),
    temp_mean_Day_t1 = mean(temp_mean_Day_t1, na.rm=T),
    temp_mean_Day_t2 = mean(temp_mean_Day_t2, na.rm=T),
    precip_min_t1 = mean(precip_min_t1, na.rm=T),
    precip_min_t2 = mean(precip_min_t2, na.rm=T),
    precip_mean_t1 = mean(precip_mean_t1, na.rm=T),
    precip_mean_t2 = mean(precip_mean_t2, na.rm=T),
    precip_max_t1 = mean(precip_max_t1, na.rm=T),
    precip_max_t2 = mean(precip_max_t2, na.rm=T),
    EVI_t1 = mean(EVI_t1, na.rm=T),
    EVI_t2 = mean(EVI_t2, na.rm=T),
    log_pop_density = mean(log_pop_density, na.rm=T),
    age_u10 = mean(age_u10, na.rm=T)
  )


s0_data = notransport %>% filter(S==0) %>%
  group_by(S, NAME_4, GID_4) %>%
  summarise(
    temp_mean_Night_t0 = mean(temp_mean_Night_t0, na.rm=T),
    temp_mean_Night_t1 = mean(temp_mean_Night_t1, na.rm=T),
    temp_mean_Night_t2 = mean(temp_mean_Night_t2, na.rm=T),
    temp_mean_Day_t0 = mean(temp_mean_Day_t0, na.rm=T),
    temp_mean_Day_t1 = mean(temp_mean_Day_t1, na.rm=T),
    temp_mean_Day_t2 = mean(temp_mean_Day_t2, na.rm=T),
    precip_min_t1 = mean(precip_min_t1, na.rm=T),
    precip_min_t2 = mean(precip_min_t2, na.rm=T),
    precip_mean_t1 = mean(precip_mean_t1, na.rm=T),
    precip_mean_t2 = mean(precip_mean_t2, na.rm=T),
    precip_max_t1 = mean(precip_max_t1, na.rm=T),
    precip_max_t2 = mean(precip_max_t2, na.rm=T),
    EVI_t1 = mean(EVI_t1, na.rm=T),
    EVI_t2 = mean(EVI_t2, na.rm=T),
    log_pop_density = mean(log_pop_density, na.rm=T),
    age_u10 = mean(age_u10, na.rm=T)
  )

# convert from long to wide by S

# calculate difference in variable ending in 0 and variable ending in 1
s0_data <- s0_data %>%
  mutate(
    temp_mean_Night_t0_diff = (temp_mean_Night_t0 - s1_data$temp_mean_Night_t0) / all_data$temp_mean_Night_t0_sd,
    temp_mean_Day_t0_diff = (temp_mean_Day_t0 - s1_data$temp_mean_Day_t0) / all_data$temp_mean_Day_t0_sd,
    temp_mean_Night_t1_diff = (temp_mean_Night_t1 - s1_data$temp_mean_Night_t1) / all_data$temp_mean_Night_t1_sd,
    temp_mean_Day_t1_diff = (temp_mean_Day_t1 - s1_data$temp_mean_Day_t1) / all_data$temp_mean_Day_t1_sd,
    temp_mean_Night_t2_diff = (temp_mean_Night_t2 - s1_data$temp_mean_Night_t2) / all_data$temp_mean_Night_t2_sd,
    temp_mean_Day_t2_diff = (temp_mean_Day_t2 - s1_data$temp_mean_Day_t2) / all_data$temp_mean_Day_t2_sd,
    precip_min_t1_diff = (precip_min_t1 - s1_data$precip_min_t1) / all_data$precip_min_t1_sd,
    precip_min_t2_diff = (precip_min_t2 - s1_data$precip_min_t2) / all_data$precip_min_t2_sd,
    precip_mean_t1_diff = (precip_mean_t1 - s1_data$precip_mean_t1) / all_data$precip_mean_t1_sd,
    precip_mean_t2_diff = (precip_mean_t2 - s1_data$precip_mean_t2) / all_data$precip_mean_t2_sd,
    precip_max_t1_diff = (precip_max_t1 - s1_data$precip_max_t1) / all_data$precip_max_t1_sd,
    precip_max_t2_diff = (precip_max_t2 - s1_data$precip_max_t2) / all_data$precip_max_t2_sd,
    EVI_t1_diff = (EVI_t1 - s1_data$EVI_t1) / all_data$EVI_t1_sd,
    EVI_t2_diff = (EVI_t2 - s1_data$EVI_t2) / all_data$EVI_t2_sd,
    log_pop_density_diff = (log_pop_density - s1_data$log_pop_density) / all_data$log_pop_density_sd,
    age_u10_diff = (age_u10 - s1_data$age_u10) / all_data$age_u10
  )

# categorize standardized mean difference --------------------------------
categorize_smd = function(var){
  case_when(
    var < -2 ~ "< -2",
    var >= -2 & var < -1 ~ "-2 to -1",
    var >= -1 & var < -0.5 ~ "-1 to -0.5",
    var >= -0.5 & var < -0.25 ~ "-0.5 to -0.25",
    var ==0 ~ "0",
    var >= -0.25 & var < 0.25 ~ "-0.25 to 0.25",
    var >= 0.25 & var < 0.5 ~ "0.25 to 0.5",
    var >= 0.5 & var < 1 ~ "0.5 to 1",
    var >= 1 & var < 2 ~ "1 to 2",
    var >= 2 ~ "> 2"
  )
}

s0_data$temp_mean_Night_t0_diff_cat = categorize_smd(s0_data$temp_mean_Night_t0_diff)
s0_data$temp_mean_Day_t0_diff_cat = categorize_smd(s0_data$temp_mean_Day_t0_diff)
s0_data$temp_mean_Night_t1_diff_cat = categorize_smd(s0_data$temp_mean_Night_t1_diff)
s0_data$temp_mean_Day_t1_diff_cat = categorize_smd(s0_data$temp_mean_Day_t1_diff)
s0_data$temp_mean_Night_t2_diff_cat = categorize_smd(s0_data$temp_mean_Night_t2_diff)
s0_data$temp_mean_Day_t2_diff_cat = categorize_smd(s0_data$temp_mean_Day_t2_diff)
s0_data$precip_min_t1_diff_cat = categorize_smd(s0_data$precip_min_t1_diff)
s0_data$precip_mean_t1_diff_cat = categorize_smd(s0_data$precip_mean_t1_diff)
s0_data$precip_max_t1_diff_cat = categorize_smd(s0_data$precip_max_t1_diff)
s0_data$precip_min_t2_diff_cat = categorize_smd(s0_data$precip_min_t2_diff)
s0_data$precip_mean_t2_diff_cat = categorize_smd(s0_data$precip_mean_t2_diff)
s0_data$precip_max_t2_diff_cat = categorize_smd(s0_data$precip_max_t2_diff)
s0_data$EVI_t1_diff_cat = categorize_smd(s0_data$EVI_t1_diff)
s0_data$EVI_t2_diff_cat = categorize_smd(s0_data$EVI_t2_diff)
s0_data$log_pop_density_diff_cat = categorize_smd(s0_data$log_pop_density_diff)
s0_data$age_u10_diff_cat = categorize_smd(s0_data$age_u10_diff)

# pivot to long, only keep NAME_4, GID_4, and diff variables
s0_data_long <- s0_data %>%
  ungroup() %>%
  dplyr::select(NAME_4, GID_4, temp_mean_Night_t0_diff_cat:age_u10_diff_cat) %>%
  pivot_longer(cols = temp_mean_Night_t0_diff_cat:age_u10_diff_cat, names_to = "variable", values_to = "value") %>%
  mutate(var_label = case_when(
    variable == "age_u10_diff_cat" ~ "Population <10 years",
    variable == "log_pop_density_diff_cat" ~ "log Population density",
    variable == "temp_mean_Day_t0_diff_cat" ~ "Mean temperature (day, t=t)",
    variable == "temp_mean_Night_t0_diff_cat" ~ "Mean temperature (night, t=t)",
    variable == "temp_mean_Day_t1_diff_cat" ~ "Mean temperature (day, t-1)",
    variable == "temp_mean_Night_t1_diff_cat" ~ "Mean temperature (night, t-1)",
    variable == "temp_mean_Day_t2_diff_cat" ~ "Mean temperature (day, t-2)",
    variable == "temp_mean_Night_t2_diff_cat" ~ "Mean temperature (night, t-2)",
    variable == "precip_max_t1_diff_cat" ~ "Max precipitation (t-1)",
    variable == "precip_mean_t1_diff_cat" ~ "Mean precipitation (t-1)",
    variable == "precip_min_t1_diff_cat" ~ "Min precipitation (t-1)",
    variable == "precip_max_t2_diff_cat" ~ "Max precipitation (t-2)",
    variable == "precip_mean_t2_diff_cat" ~ "Mean precipitation (t-2)",
    variable == "precip_min_t2_diff_cat" ~ "Min precipitation (t-2)",
    variable == "EVI_t1_diff_cat" ~ "EVI (t-1)",
    variable == "EVI_t2_diff_cat" ~ "EVI (t-2)"
  )) %>%
  mutate(value = factor(value, levels =c(
    "< -2", "-2 to -1", "-1 to -0.5", "-0.5 to -0.25", "0", "-0.25 to 0.25", "0.25 to 0.5", "0.5 to 1", "1 to 2", "> 2"
  ))) %>%
  mutate(variable =  sub("_diff_cat$", "", variable))


# order transport results by latitude ----------------------------------------------------------
# Calculate mean latitude for each feature
# In order to order the plot from north to south
SEN_Adm_4 = readRDS(paste0(data_path, "SEN_Adm_4.RDS"))
SEN_Adm_4_sf = st_as_sf(SEN_Adm_4)

shapefile_with_mean_lat <- SEN_Adm_4_sf %>%
  mutate(mean_latitude = map_dbl(geometry, ~mean(st_coordinates(.x)[,2]))) %>%
  arrange(mean_latitude) %>%
  mutate(latitude_order = seq(1, nrow(.))) %>%
  mutate(NAME_4 = ifelse(NAME_4=="Missirah", "Missirah (Diourbel)", NAME_4))

plot_df <- left_join(s0_data_long, shapefile_with_mean_lat, by = c("GID_4","NAME_4")) %>%
  mutate(NAME_4 = fct_reorder(NAME_4, latitude_order)) %>%
  mutate(var_label = factor(var_label, levels = c(
    "Mean temperature (night, t=t)",
    "Mean temperature (night, t-1)",
    "Mean temperature (night, t-2)",
    "Mean temperature (day, t=t)",
    "Mean temperature (day, t-1)",
    "Mean temperature (day, t-2)",
    "Min precipitation (t-1)",
    "Min precipitation (t-2)",
    "Mean precipitation (t-1)",
    "Mean precipitation (t-2)",
    "Max precipitation (t-1)",
    "Max precipitation (t-2)",
    "EVI (t-1)",
    "EVI (t-2)",
    "log Population density",
    "Population <10 years"
  )))


covariate_plot <- ggplot(plot_df, aes(y = NAME_4, x = var_label)) +
  geom_point(aes(fill=value), size =4, col = "black", shape=21, stroke=0.2) +
  scale_fill_manual("Standardized\nmean difference",
                    values = c(
                      "#0976ba", "#3391cc", "#74bbe8","#abdaf7",
                      "#d7eefc",
                      "#fce39f","#e6c15e","#d6a92d", "#ba8b09","gray"
                    ),
                    na.value = "gray",
                    labels = function(x) ifelse(is.na(x), "Missing", x)) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(angle = 90, hjust = 0, vjust = 0),
    # axis.text.y = element_blank(),
    axis.title.y = element_blank(),
    # axis.title.x = element_blank(),
    strip.placement = "outside",
    strip.text.x = element_text(size = 10, face = "bold"),
    axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0),
    axis.ticks.x.top = element_line(),
    axis.ticks.x.bottom = element_blank()
  ) +
  xlab("")+
  scale_x_discrete(position = "top")


ggsave(covariate_plot, filename = paste0(figure_path, "plot-nontransport-covariate.pdf"),
       width = 8, height = 12, units = "in")




