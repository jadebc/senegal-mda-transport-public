############################################################
# Senegal MDA trial transportability

# DR2 (doubly robust with normalized weights) script
# Adapted from Dahabreh et al., 2019 Stat Med
############################################################

rm(list=ls())
source(paste0(here::here(), "/0-config.R"))

#prevent using scientific notations
options(scipen = 999)

# load trial data ----------------------------------------------------------
d <- readRDS(paste0(data_path, "analysis-data-all-monthly.RDS")) %>%
  filter(month>=7 & year>2020) %>%
  mutate(log_pop_dens = log(pop_density)) %>%
  mutate(age_u10 = case_when(
    S==1 ~ (avgpop_under10_2021/avgpop_2021)*100,
    S==0 ~ age_under_5_percent + age_5_to_9_percent
  ))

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
  "EVI_t1", "EVI_t2",
  "age_u10"
)

assert_that(all(all_Xs %in% colnames(d)), msg = "Some covariates not in data")


# restrict to areas where SMC has been offered
d <- d  %>%  filter(SMC_area==1)


# define non-study subregion at admin level 4 --------------------------------
# exclude areas with substantially higher population density
dgid4 <- d %>%
  group_by(GID_4) %>%
  summarise(pop_density = mean(pop_density)) %>%
  mutate(log_pop_dens = log(pop_density))  %>%
  mutate(drop = ifelse(pop_density>152, 1, 0))

dropped_gid4 = dgid4$GID_4[dgid4$drop==1]
non_study_subregion_IDs_GID4 = as.list(unique(d$GID_4[d$S==0 & (!d$GID_4 %in% dropped_gid4)]))

saveRDS(non_study_subregion_IDs_GID4, paste0(results_path,"non_study_subregion_IDs_GID4.RDS"))

# estimation for GID 4 ------------------------------------------------
set.seed(123)
# obtain point estimate and variance using DR2 model for all valid areas
transported_DR2_estimate_list_GID4 <- list()
transported_pS_list_GID4 <- list()

## 2021 ------------------------------------------------
for(i in 1:length(non_study_subregion_IDs_GID4)){
print(i)
  DR2_estimate <- transport_DR(
    s1_data_A1 = d %>% filter(S==1 & arm=="MDA" & year==2021),
    s1_data_A0 = d %>% filter(S==1 & arm=="SMC" & year==2021),
    s0_data = d %>% filter(S==0 & year==2021 & GID_4==unlist(non_study_subregion_IDs_GID4[i])),
    label = unlist(non_study_subregion_IDs_GID4[i]),
    Xs = all_Xs,
    Y = "numcases")

  transported_DR2_estimate_list_GID4[[i]] <- DR2_estimate
  transported_pS_list_GID4[[i]] <- DR2_estimate$pS

  # Bootstrap
  if (!is.na(transported_DR2_estimate_list_GID4[[i]]$res$DR2_reduction)){
    set.seed(2024)
    DR_bootstrap_list <-get_bootstrap_SEs(
      s1_data_A1 = d %>% filter(S==1 & arm=="MDA" & year==2021),
      s1_data_A0 = d %>% filter(S==1 & arm=="SMC" & year==2021),
      s0_data = d %>% filter(S==0  & year==2021 & GID_4==unlist(non_study_subregion_IDs_GID4[i])),
      Xs = all_Xs,
      Y = "numcases",
      label = unlist(non_study_subregion_IDs_GID4[i]),
      nboot = 1000,
      transport_fun = transport_DR_BS
    )

  table_bootstrap <- data.frame(
    reduction_median_bs = median(DR_bootstrap_list$DR2_reduction, na.rm = T),
    reduction_mean_bs = mean(DR_bootstrap_list$DR2_reduction, na.rm = T),
    reduction_lb_bs = quantile(DR_bootstrap_list$DR2_reduction, probs=0.025, na.rm = T),
    reduction_ub_bs = quantile(DR_bootstrap_list$DR2_reduction, probs=0.975, na.rm = T)
  )

  saveRDS(DR_bootstrap_list, paste0(results_path,"/bs_2021/DR2_GID4_BS_list_",non_study_subregion_IDs_GID4[i],".RDS"))
  saveRDS(table_bootstrap, paste0(results_path,"/bs_2021/DR2_GID4_BS_table_",non_study_subregion_IDs_GID4[i],".RDS"))

  } else {
    table_bootstrap <- data.frame(
      reduction_median_bs = NA,
      reduction_mean_bs = NA,
      reduction_lb_bs = NA,
      reduction_ub_bs = NA
    )
  }

    table_bootstrap <- data.frame(
      reduction_median_bs = NA,
      reduction_mean_bs = NA,
      reduction_lb_bs = NA,
      reduction_ub_bs = NA
    )

  transported_DR2_estimate_list_GID4[[i]] <- cbind(transported_DR2_estimate_list_GID4[[i]]$res, table_bootstrap)

}
res_combined <- bind_rows(transported_DR2_estimate_list_GID4)
names(res_combined) = NULL
colnames(res_combined) = colnames(transported_DR2_estimate_list_GID4[[1]])
names(transported_pS_list_GID4) = unlist(non_study_subregion_IDs_GID4)

saveRDS(res_combined, paste0(results_path,"DR2_estimate_GID4.RDS"))
saveRDS(transported_pS_list_GID4, paste0(results_path,"DR2_pS_GID4.RDS"))






# estimation for GID 4 ------------------------------------------------
set.seed(123)
# obtain point estimate and variance using DR2 model for all valid areas
transported_DR2_estimate_list_GID4_2022 <- list()
transported_pS_list_GID4_2022 <- list()

## 2022 ------------------------------------------------
for(i in 1:length(non_study_subregion_IDs_GID4)){
  print(i)

  DR2_estimate_2022 <- transport_DR(
    s1_data_A1 = d %>% filter(S==1 & arm=="MDA" & year==2022),
    s1_data_A0 = d %>% filter(S==1 & arm=="SMC" & year==2022),
    s0_data = d %>% filter(S==0 & year==2022 & GID_4==unlist(non_study_subregion_IDs_GID4[i])),
    label = unlist(non_study_subregion_IDs_GID4[i]),
    Xs = all_Xs,
    Y = "numcases")

  transported_DR2_estimate_list_GID4_2022[[i]] <- DR2_estimate_2022
  transported_pS_list_GID4_2022[[i]] <- DR2_estimate_2022$pS

  table_bootstrap <- data.frame(
    reduction_median_bs = NA,
    reduction_mean_bs = NA,
    reduction_lb_bs = NA,
    reduction_ub_bs = NA
  )

  # Bootstrap
  if (!is.na(transported_DR2_estimate_list_GID4_2022[[i]]$res$DR2_reduction)){
    set.seed(2024)
    DR_bootstrap_list <-get_bootstrap_SEs(
      s1_data_A1 = d %>% filter(S==1 & arm=="MDA" & year==2022),
      s1_data_A0 = d %>% filter(S==1 & arm=="SMC" & year==2022),
      s0_data = d %>% filter(S==0  & year==2022 & GID_4==unlist(non_study_subregion_IDs_GID4[i])),
      Xs = all_Xs,
      Y = "numcases",
      label = unlist(non_study_subregion_IDs_GID4[i]),
      nboot = 1000,
      transport_fun = transport_DR_BS
    )

    table_bootstrap <- data.frame(
      reduction_median_bs = median(DR_bootstrap_list$DR2_reduction, na.rm = T),
      reduction_mean_bs = mean(DR_bootstrap_list$DR2_reduction, na.rm = T),
      reduction_lb_bs = quantile(DR_bootstrap_list$DR2_reduction, probs=0.025, na.rm = T),
      reduction_ub_bs = quantile(DR_bootstrap_list$DR2_reduction, probs=0.975, na.rm = T)
    )

    saveRDS(DR_bootstrap_list, paste0(results_path,"/bs_2022/DR2_GID4_BS_list_",non_study_subregion_IDs_GID4[i],"_2022.RDS"))
    saveRDS(table_bootstrap, paste0(results_path,"/bs_2022/DR2_GID4_BS_table_",non_study_subregion_IDs_GID4[i],"_2022.RDS"))


  } else {
  table_bootstrap <- data.frame(
    reduction_median_bs = NA,
    reduction_mean_bs = NA,
    reduction_lb_bs = NA,
    reduction_ub_bs = NA
  )
  }

  transported_DR2_estimate_list_GID4_2022[[i]] <- cbind(transported_DR2_estimate_list_GID4_2022[[i]]$res, table_bootstrap)

}
res_combined_2022 <- bind_rows(transported_DR2_estimate_list_GID4_2022)
names(res_combined_2022) = NULL
colnames(res_combined_2022) = colnames(transported_DR2_estimate_list_GID4_2022[[1]])
names(transported_pS_list_GID4_2022) = unlist(non_study_subregion_IDs_GID4)

saveRDS(res_combined_2022, paste0(results_path,"DR2_estimate_GID4_2022.RDS"))
saveRDS(transported_pS_list_GID4_2022, paste0(results_path,"DR2_pS_GID4_2022.RDS"))



