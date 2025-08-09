############################################################
# Senegal MDA trial transportability

# Validation analysis

# Fit transportability model within the geographic area
# in the immediate vicinity around the trial clusters
############################################################

rm(list=ls())
source(paste0(here::here(), "/0-config.R"))

#prevent using scientific notations
options(scipen = 999)

# load trial data ----------------------------------------------------------
d_S0 <- readRDS(paste0(data_path, "analysis-data-all-monthly-validation.RDS")) %>%
  filter(month>=7 & year>2020) %>%
  mutate(log_pop_dens = log(pop_density)) %>%
  mutate(age_u10 = (age_under_5_percent + age_5_to_9_percent))  %>%
  rename(GID_4 = ID) %>%
  mutate(GID_4 = as.character(GID_4),
         arm = NA,
         GID_0 = NA,
         NAME_0 = NA,
         GID_2 = NA,
         NAME_2 = NA,
         GID_3 = NA,
         NAME_3 = NA,
         NAME_4 = "Trial site",
         numcases = NA)

d_S1 <- readRDS(paste0(data_path, "analysis-data-all-monthly.RDS")) %>%
  filter(month>=7 & year>2020 & S==1) %>%
  mutate(log_pop_dens = log(pop_density),
         log_sw_t0 = log(sw_t0+0.01),
         log_sw_t1 = log(sw_t1+0.01),
         log_sw_t2 = log(sw_t2+0.01)) %>%
  mutate(age_u10 = (avgpop_under10_2021/avgpop_2021)*100)

d <- bind_rows(d_S0, d_S1 %>% dplyr::select(all_of(colnames(d_S0))))

d = add_column(d, id = 1:nrow(d), .before = 1)

na_check <- sapply(d, function(x) sum(is.na(x)))
nan_check <- sapply(d, function(x) sum(is.nan(x)))
inf_check <- sapply(d, function(x) sum(is.infinite(x)))
print(data.frame(na_check, nan_check, inf_check))

# define effect measure modifiers ------------------------------------------
all_Xs = c(
  "precip_mean_t1", "precip_mean_t2", "precip_min_t1", "precip_min_t2",
  "precip_max_t1", "precip_max_t2", "temp_mean_Day_t1", "temp_mean_Day_t2",
  "temp_mean_Night_t0",
  "temp_mean_Night_t1", "temp_mean_Night_t2",
  "EVI_t1", "EVI_t2"
)

# age <10 and log pop dens excluded because there was only 1 unique value for S0

assert_that(all(all_Xs %in% colnames(d)), msg = "Some covariates not in data")

# estimation for GID 4 ------------------------------------------------
set.seed(123)

## 2021 ------------------------------------------------

  DR2_estimate <- transport_DR(
    s1_data_A1 = d %>% filter(S==1 & arm=="MDA" & year==2021),
    s1_data_A0 = d %>% filter(S==1 & arm=="SMC" & year==2021),
    s0_data = d %>% filter(S==0 & year==2021),
    label = "Trial village hull",
    Xs = all_Xs,
    Y = "numcases")

  # Bootstrap
    set.seed(2024)
    DR_bootstrap_list <-get_bootstrap_SEs(
      s1_data_A1 = d %>% filter(S==1 & arm=="MDA" & year==2021),
      s1_data_A0 = d %>% filter(S==1 & arm=="SMC" & year==2021),
      s0_data = d %>% filter(S==0 & year==2021),
      Xs = all_Xs,
      Y = "numcases",
      label = "Trial village hull",
      nboot = 1000,
      transport_fun = transport_DR_BS
    )

  table_bootstrap <- data.frame(
    reduction_median_bs = median(DR_bootstrap_list$DR2_reduction, na.rm = T),
    reduction_mean_bs = mean(DR_bootstrap_list$DR2_reduction, na.rm = T),
    reduction_lb_bs = quantile(DR_bootstrap_list$DR2_reduction, probs=0.025, na.rm = T),
    reduction_ub_bs = quantile(DR_bootstrap_list$DR2_reduction, probs=0.975, na.rm = T)
  )

  saveRDS(DR_bootstrap_list, paste0(results_path,"bs_2021/DR2_BS_list_trial_area.RDS"))
  saveRDS(table_bootstrap, paste0(results_path,"bs_2021/DR2_BS_table_trial_area.RDS"))


  saveRDS(DR2_estimate, paste0(results_path,"DR2_estimate_trial_area.RDS"))
  saveRDS(DR2_estimate$pS, paste0(results_path,"DR2_pS_trial_area.RDS"))




# estimation for GID 4 ------------------------------------------------
set.seed(123)

## 2022 ------------------------------------------------

  DR2_estimate_2022 <- transport_DR(
    s1_data_A1 = d %>% filter(S==1 & arm=="MDA" & year==2022),
    s1_data_A0 = d %>% filter(S==1 & arm=="SMC" & year==2022),
    s0_data = d %>% filter(S==0 & year==2022),
    label = "Trial village hull",
    Xs = all_Xs,
    Y = "numcases")

  # Bootstrap
    set.seed(2024)
    DR_bootstrap_list <-get_bootstrap_SEs(
      s1_data_A1 = d %>% filter(S==1 & arm=="MDA" & year==2022),
      s1_data_A0 = d %>% filter(S==1 & arm=="SMC" & year==2022),
      s0_data = d %>% filter(S==0 & year==2022),
      Xs = all_Xs,
      Y = "numcases",
      label = "Trial village hull",
      nboot = 1000,
      transport_fun = transport_DR_BS
    )

    table_bootstrap <- data.frame(
      reduction_median_bs = median(DR_bootstrap_list$DR2_reduction, na.rm = T),
      reduction_mean_bs = mean(DR_bootstrap_list$DR2_reduction, na.rm = T),
      reduction_lb_bs = quantile(DR_bootstrap_list$DR2_reduction, probs=0.025, na.rm = T),
      reduction_ub_bs = quantile(DR_bootstrap_list$DR2_reduction, probs=0.975, na.rm = T)
    )

    saveRDS(DR_bootstrap_list, paste0(results_path,"bs_2022/DR2_BS_list_trial_area_2022.RDS"))
    saveRDS(table_bootstrap, paste0(results_path,"bs_2022/DR2_BS_table_trial_area_2022.RDS"))


saveRDS(DR2_estimate_2022, paste0(results_path,"DR2_estimate_trial_area_2022.RDS"))
saveRDS(DR2_estimate_2022$pS, paste0(results_path,"DR2_pS_trial_area_2022.RDS"))

