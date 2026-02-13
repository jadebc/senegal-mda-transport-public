###################################################
# Senegal MDA transportability analysis
# Table of effect modification results
# tests on ratio and additive scales

# Appendix 3. Heterogeneity of the effect of MDA vs. control in the intervention year (2021)
# Appendix 4. Heterogeneity of the effect of MDA vs. control in the post-intervention year (2022)
###################################################

rm(list=ls())
source(paste0(here::here(), "/0-config.R"))
library(stringr)
library(forcats)
library(here)
select <- dplyr::select

data_2021 <- read_excel(paste0(data_path, "intx_measure_results_2021.xlsx"))
data_2022 <- read_excel(paste0(data_path, "intx_measure_results_2022.xlsx"))

create_effect_modification_table <- function(data, year) {
  nice_labels <- c(
    # GID4 variables
    "gid4_1" = "Koussanar",
    "gid4_2" = "Sinthiou Maleme",
    "gid4_3" = "Missirah",
    "gid4_4" = "Netteboulou",

    # Temperature variables
    "temp_mean_night_t1" = "Nighttime mean",
    "temp_mean_day_t1" = "Daytime mean",

    # Precipitation variables
    "precip_min_t2" = "Minimum",
    "precip_mean_t2" = "Mean",
    "precip_max_t2" = "Maximum",

    # Other variables
    "pop_density" = "Population density",
    "age_u10" = "Population < 10 years",
    "evi_t2" = "Enhanced vegetation index",
    "hf_motorized_time" = "Motorized time to healthcare facility",
    "hf_walk_time" = "Walk time to healthcare facility",
    "nighttimelight" = "Nighttime lights"
  )

  table_data <- data %>%
    mutate(Variable = gsub("_above_median", "", Variable)) %>%
    mutate(year = year) %>%
    # Filter to keep only the specified variables
    filter(Variable %in% c(
      "gid4_1", "gid4_2", "gid4_3", "gid4_4",
      "temp_mean_night_t1", "temp_mean_day_t1",
      "precip_min_t2", "precip_mean_t2", "precip_max_t2",
      "pop_density", "age_u10","nighttimelight",
      "evi_t2",
      "hf_motorized_time",
      "hf_walk_time"
    )) %>%
    select(Variable, RR11_vs_00_est, Ratio_scale_expected, Ratio_scale_est, Ratio_Scale_p, RERI, RERI_lb, RERI_ub, RERI_p) %>%
    mutate(across(c(RR11_vs_00_est, Ratio_scale_expected, Ratio_scale_est, RERI, RERI_lb, RERI_ub),
                  ~ formatC(.x, digits = 2, format = "f", flag = "0")),
           across(c(Ratio_Scale_p, RERI_p),
                  ~ formatC(.x, digits = 3, format = "f", flag = "0"))) %>%
    mutate(nice_label = nice_labels[Variable]) %>%
    mutate(RERI = RERI ) %>%
    select(Variable, nice_label, RR11_vs_00_est, Ratio_scale_expected, Ratio_scale_est, Ratio_Scale_p, RERI, RERI_p)

  # Create the ordered factor levels
  factor_levels <- c(
    "Communautes Rurales", "Koussanar", "Sinthiou Maleme", "Netteboulou", "Missirah",
    "Temperature", "Nighttime mean", "Daytime mean",
    "Precipitation", "Minimum", "Mean", "Maximum",
    "Other",
    "Population < 10 years",
    "Population density",
    "Enhanced vegetation index","Nighttime lights",
    "Motorized time to healthcare facility", "Walk time to healthcare facility"
  )

  table_data <- bind_rows(
    tibble(Variable = "", nice_label = "Communautes Rurales", RR11_vs_00_est = "", Ratio_scale_expected = "",
           Ratio_scale_est = "", Ratio_Scale_p = "", RERI = "", RERI_p = ""),
    table_data %>% filter(str_detect(Variable, "^gid4_")),
    tibble(Variable = "", nice_label = "Temperature", RR11_vs_00_est = "", Ratio_scale_expected = "",
           Ratio_scale_est = "", Ratio_Scale_p = "", RERI = "", RERI_p = ""),
    table_data %>% filter(str_detect(Variable, "^temp_")),
    tibble(Variable = "", nice_label = "Precipitation", RR11_vs_00_est = "", Ratio_scale_expected = "",
           Ratio_scale_est = "", Ratio_Scale_p = "", RERI = "", RERI_p = ""),
    table_data %>% filter(str_detect(Variable, "^precip_")),
    tibble(Variable = "", nice_label = "Other", RR11_vs_00_est = "", Ratio_scale_expected = "",
           Ratio_scale_est = "", Ratio_Scale_p = "", RERI = "", RERI_p = ""),
    table_data %>% filter(Variable %in% c("age_u10",
                                          "pop_density",
                                          "evi_t2",
                                          "nighttimelight",
                                          "hf_motorized_time",
                                          "hf_walk_time"))
  ) %>%
    select(nice_label, RR11_vs_00_est, Ratio_scale_expected, Ratio_scale_est, Ratio_Scale_p, RERI, RERI_p) %>%
    mutate(nice_label = factor(nice_label, levels = factor_levels, ordered = TRUE)) %>%
    arrange(nice_label)

  colnames(table_data) <- c("Potential modifier",
                            "Observed joint RR for MDA and modifier",
                            "Expected joint RR for MDA and modifier",
                            "Measure of effect modification on multiplicative scale",
                            "p-value",
                            "Measure of effect modification on additive scale",
                            "p-value")

  return(table_data)
}

# Usage:
table_2021 <- create_effect_modification_table(data_2021, 2021)
table_2022 <- create_effect_modification_table(data_2022, 2022)

# Save
write.csv(table_2021, paste0(figure_path, "table-em-intx-2021.csv"))
write.csv(table_2022, paste0(figure_path, "table-em-intx-2022.csv"))
