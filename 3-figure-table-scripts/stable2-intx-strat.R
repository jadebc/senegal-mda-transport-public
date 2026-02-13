###################################################
# Senegal MDA transportability analysis
# Table of effect modification results
# tests on ratio and additive scales

# Appendix 2. Percent reduction in malaria incidence for MDA vs.
# control stratified by potential effect modifiers
###################################################

rm(list=ls())
source(paste0(here::here(), "/0-config.R"))
library(stringr)
library(forcats)
select <- dplyr::select

data_2021 <- read_excel(paste0(data_path, "intx_stratified_results_2021.xlsx")) %>%
  mutate(Variable = gsub("_above_median", "", Variable)) %>%
  mutate(year = 2021)
data_2022 <- read_excel(paste0(data_path, "intx_stratified_results_2022.xlsx")) %>%
  mutate(Variable = gsub("_above_median", "", Variable)) %>%
  mutate(year = 2022)
all_data <- bind_rows(data_2021, data_2022)

lower_df <- all_data %>%
  select(Variable, year, starts_with("Lower_")) %>%
  pivot_longer(
    cols = starts_with("Lower_"),
    names_to = ".value",
    names_pattern = "Lower_(.*)",
    values_to = c("Coef", "SE", "CI_Lower", "CI_Upper")
  ) %>%
  mutate(level = "Below Median")

higher_df <- all_data %>%
  select(Variable, year, starts_with("Higher_")) %>%
  pivot_longer(
    cols = starts_with("Higher_"),
    names_to = ".value",
    names_pattern = "Higher_(.*)",
    values_to = c("Coef", "SE", "CI_Lower", "CI_Upper")
  ) %>%
  mutate(level = "Above Median")

# Combine the two dataframes
plot_df <- bind_rows(lower_df, higher_df) %>%
  arrange(Variable) %>%
  mutate(Coef_red = 1- Coef,
         ub_red = 1-CI_Lower,
         lb_red = 1-CI_Upper) %>%
  mutate(Variable = ifelse(Variable=="SEN.12.4.1.1_1", "Koussanar", Variable)) %>%
  mutate(Variable = ifelse(Variable=="SEN.12.4.1.2_1", "Sinthiou Maleme", Variable)) %>%
  mutate(Variable = ifelse(Variable=="SEN.12.4.3.3_1", "Netteboulou", Variable)) %>%
  mutate(Variable = ifelse(Variable=="SEN.12.4.3.2_1", "Missirah", Variable))  %>%
  mutate(
  est_ci = paste0(sprintf("%0.0f", Coef_red*100), " (", sprintf("%0.0f", lb_red*100), ", ",
                  sprintf("%0.0f", ub_red*100), ")"))

# Pivot to have separate columns for 2021 and 2022
df_2021 <- plot_df %>% filter(year==2021) %>% dplyr::select(Variable, level, est_ci) %>%
  rename(year2021 = est_ci)
df_2022 <- plot_df %>% filter(year==2022) %>% dplyr::select(Variable, level, est_ci) %>%
  rename(year2022 = est_ci)

table_df <- full_join(df_2021, df_2022, by = c("Variable","level")) %>%
  filter(Variable %in% c("age_u10", "nighttimelight",
                         "EVI_t2", "hf_motorized_time",
                         "hf_walk_time", "Koussanar", "Missirah", "Netteboulou","Sinthiou Maleme",
                         "pop_density", "precip_max_t1", "precip_mean_t1", "precip_min_t1",
                         "temp_mean_Day_t1", "temp_mean_Night_t1"))

# drop GID4 if below median value
drops = which(table_df$level=="Below Median" & table_df$Variable %in% c("Koussanar", "Missirah", "Netteboulou","Sinthiou Maleme"))

table_df <- table_df[-drops, ] %>%
  mutate(Variable = factor(Variable, levels = c("Koussanar", "Sinthiou Maleme", "Netteboulou","Missirah",
                                "temp_mean_Night_t1", "temp_mean_Day_t1",
                                "precip_min_t1","precip_mean_t1", "precip_max_t1",
                                "pop_density","hf_walk_time","hf_motorized_time",
                                "EVI_t2","age_u10", "nighttimelight"
                                 ))) %>%
  mutate(level = fct_relevel(level, "Below Median", "Above Median")) %>%
  arrange(Variable, level)

# Save the table
write.csv(table_df, paste0(figure_path, "stable2_intx_stratified.csv"), row.names = FALSE)
