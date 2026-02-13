###################################################
# Senegal MDA transportability analysis
# Table of environmental variables by arm

# Appendix 1. Potential effect modifier values by study arm in July-December 2021
###################################################

rm(list=ls())
library(reshape2)

source(paste0(here::here(), "/0-config.R"))
merged_data <- readRDS(paste0(data_path, "analysis-data-all-monthly.RDS")) %>%
  filter(year %in% c(2021, 2022) & month %in% c(7:12))

trial <- merged_data %>% filter(S==1)

trial_baseline <- trial %>% filter(year==2021) %>%
  mutate(age_u10 = case_when(
    S==1 ~ (avgpop_under10_2021/avgpop_2021)*100,
    S==0 ~ age_under_5_percent + age_5_to_9_percent
  ))

trial_mean <- trial_baseline %>% group_by(mda) %>%
  summarise(
    precip_min_t1 = mean(precip_min_t1),
    precip_min_t2 = mean(precip_min_t2),
    precip_mean_t1 = mean(precip_mean_t1, na.rm=T),
    precip_mean_t2 = mean(precip_mean_t2, na.rm=T),
    precip_max_t1 = mean(precip_max_t1),
    precip_max_t2 = mean(precip_max_t2),
    temp_Day_t0 = mean(temp_mean_Day_t0),
    temp_Day_t1 = mean(temp_mean_Day_t1),
    temp_Day_t2 = mean(temp_mean_Day_t2),
    temp_Night_t0 = mean(temp_mean_Night_t0, na.rm=T),
    temp_Night_t1 = mean(temp_mean_Night_t1, na.rm=T),
    temp_Night_t2 = mean(temp_mean_Night_t2, na.rm=T),
    EVI_t1 = mean(EVI_t1),
    EVI_t2 = mean(EVI_t2),
    pop_density = mean(pop_density),
    age_u10 = mean(age_u10),
    nighttime_light = mean(nighttime_light),
    hf_walk_time_mean = mean(hf_walk_time_mean, na.rm=T),
    hf_motorized_time_mean = mean(hf_motorized_time_mean, na.rm=T)
  ) %>% pivot_longer(cols = -mda, names_to = "variable", values_to = "value")

trial_sd <- trial_baseline %>% group_by(mda) %>%
  summarise(
    precip_min_t1 = sd(precip_min_t1),
    precip_min_t2 = sd(precip_min_t2),
    precip_mean_t1 = sd(precip_mean_t1, na.rm=T),
    precip_mean_t2 = sd(precip_mean_t2, na.rm=T),
    precip_max_t1 = sd(precip_max_t1),
    precip_max_t2 = sd(precip_max_t2),
    temp_Day_t0 = sd(temp_mean_Day_t0),
    temp_Day_t1 = sd(temp_mean_Day_t1),
    temp_Day_t2 = sd(temp_mean_Day_t2),
    temp_Night_t0 = sd(temp_mean_Night_t0, na.rm=T),
    temp_Night_t1 = sd(temp_mean_Night_t1, na.rm=T),
    temp_Night_t2 = sd(temp_mean_Night_t2, na.rm=T),
    EVI_t1 = sd(EVI_t1),
    EVI_t2 = sd(EVI_t2),
    pop_density = sd(pop_density),
    age_u10 = sd(age_u10),
    nighttime_light = sd(nighttime_light),
    hf_walk_time_mean = sd(hf_walk_time_mean),
    hf_motorized_time_mean = sd(hf_motorized_time_mean)

  ) %>% pivot_longer(cols = -mda, names_to = "variable", values_to = "value")

table_mean_mda <- trial_mean %>% filter(mda==1) %>% dplyr::select(-mda)
table_mean_smc <- trial_mean %>% filter(mda==0) %>% dplyr::select(-mda)

table_sd_mda <- trial_sd %>% filter(mda==1) %>% dplyr::select(-mda)
table_sd_smc <- trial_sd %>% filter(mda==0) %>% dplyr::select(-mda)

final_table <- full_join(table_mean_mda, table_mean_smc, by = "variable") %>%
  rename(mda_mean = value.x,
         smc_mean = value.y) %>%
  full_join(table_sd_mda, by = "variable") %>%
  full_join(table_sd_smc, by = "variable") %>%
  rename(mda_sd = value.x,
         smc_sd = value.y) %>%
  mutate(mda = paste0(sprintf("%0.1f", mda_mean), " (", sprintf("%0.1f", mda_sd), ")"),
         smc = paste0(sprintf("%0.1f", smc_mean), " (", sprintf("%0.1f", smc_sd), ")"))

final_table <- full_join(table_mean_mda, table_mean_smc, by = "variable") %>%
  rename(mda_mean = value.x,
         smc_mean = value.y) %>%
  full_join(table_sd_mda, by = "variable") %>%
  full_join(table_sd_smc, by = "variable") %>%
  rename(mda_sd = value.x,
         smc_sd = value.y) %>%
  mutate(mda = case_when(
    grepl("evi", variable, ignore.case = TRUE) ~ paste0(sprintf("%0.0f", mda_mean), " (", sprintf("%0.0f", mda_sd), ")"),
    grepl("precip", variable, ignore.case = TRUE) ~ paste0(sprintf("%0.0f", mda_mean), " (", sprintf("%0.0f", mda_sd), ")"),
    TRUE ~ paste0(sprintf("%0.1f", mda_mean), " (", sprintf("%0.1f", mda_sd), ")")
  ),
  smc = case_when(
    grepl("evi", variable, ignore.case = TRUE) ~ paste0(sprintf("%0.0f", smc_mean), " (", sprintf("%0.0f", smc_sd), ")"),
    grepl("precip", variable, ignore.case = TRUE) ~ paste0(sprintf("%0.0f", mda_mean), " (", sprintf("%0.0f", mda_sd), ")"),
    TRUE ~ paste0(sprintf("%0.1f", smc_mean), " (", sprintf("%0.1f", smc_sd), ")")
  )) %>% dplyr::select(variable, mda, smc)

write.csv(final_table, paste0(figure_path, "table-modifiers-arm.csv"), row.names = FALSE)

