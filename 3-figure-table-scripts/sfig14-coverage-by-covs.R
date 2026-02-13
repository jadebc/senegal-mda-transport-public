###################################################
# Senegal MDA transportability analysis
# Figure for sensitivity analysis
# Scatter plots and Spearman correlation coefficients
# between effect modifiers and MDA coverage

# Appendix 14
###################################################
rm(list=ls())
source(paste0(here::here(), "/0-config.R"))
library(readstata13)
library(ggplot2)
library(dplyr)
library(openxlsx)
library(epiDisplay)

# Upload databases ------

# __ Upload coverage data
mda_vill <- read.xlsx(paste0(box_shared_path, 'MDA Coverage - Median Village-Level MDA Coverage Across Rounds (Receipt of All Three Doses of DP).xlsx'))

# __ Upload EMM data
emm <- read.csv( paste0(data_path, "trial-data-EM-yearly.csv")) %>%
  filter(year==2021) %>%
  dplyr::select(year, arm, vnum,
                malariaprevalence, vilpopavg,
                pop_density,
           hf_walk_time_mean, hf_motorized_time_mean,
           precip_mean_t1, precip_mean_t2,
           temp_mean_Day_t1, EVI_t1) %>%
  right_join(., mda_vill, by='vnum')


# ** MDA Coverage vs Baseline Prev ** ------

# Correlation test
cor.test(emm$malariaprevalence, emm$allthree, use = "complete.obs", method = "spearman")
# 0.07608914 ; p-value = 0.6894

# Plot coverage
ggplot(data=emm, aes(x=malariaprevalence, y=allthree)) +
  geom_point() +
  theme_minimal() +
  xlab('Baseline malaria prevalence (%)') +
  ylab('Median Coverage (%)') +
  annotate("text", x = 15, y = 55, label = expression(rho == -0.076 ~ "; p = 0.69"), color='red', parse = FALSE) +
  scale_y_continuous(limit=c(55, 85))




# ** MDA Coverage vs Pop Density ** ------

# Correlation test
cor.test(emm$pop_density, emm$allthree,
         use = "complete.obs", method = "spearman") # 0.02424917; p-value = 0.8991

# Plot coverage
ggplot(data=emm, aes(x=pop_density, y=allthree)) +
  geom_point() +
  theme_minimal() +
  xlab('Population density') +
  ylab('Median Coverage (%))') +
  annotate("text", x = 100, y = 55, label = expression(rho == -0.024 ~ "; p = 0.90"), color='red', parse = FALSE) +
  scale_y_continuous(limit=c(55, 85))



# ** MDA Coverage vs Precipitation (T-2) ** ------

# Correlation test
cor.test(emm$precip_mean_t2, emm$allthree,
         use = "complete.obs", method = "spearman") # 0.3920347; p-value = 0.03214

# Plot coverage
ggplot(data=emm, aes(x=precip_mean_t2, y=allthree)) +
  geom_point() +
  theme_minimal() +
  xlab('Precipitation') +
  ylab('Median Coverage (%))') +
  annotate("text", x = 150, y = 55, label = expression(rho == 0.392 ~ "; p = 0.032"), color='red', parse = FALSE) +
  scale_y_continuous(limit=c(55, 85))



# ** MDA Coverage vs Precipitation (T-2) ** ------

# Correlation test
cor.test(emm$precip_mean_t1, emm$allthree,
         use = "complete.obs", method = "spearman") #0.06185338; p-value = 0.7454

# Plot coverage
ggplot(data=emm, aes(x=precip_mean_t1, y=allthree)) +
  geom_point() +
  theme_minimal() +
  xlab('Precipitation') +
  ylab('Median Coverage (%))') +
  annotate("text", x = 120, y = 55, label = expression(rho == 0.062 ~ "; p = 0.75"), color='red', parse = FALSE) +
  scale_y_continuous(limit=c(55, 85))





# ** MDA Coverage vs Temperature (t-1) ** ------

# Correlation test
cor.test(emm$temp_mean_Day_t1, emm$allthree,
         use = "complete.obs", method = "spearman") #-0.4458783; p-value = 0.01353

# Plot coverage
ggplot(data=emm, aes(x=temp_mean_Day_t1, y=allthree)) +
  geom_point() +
  theme_minimal() +
  xlab('Temperature') +
  ylab('Median Coverage (%))') +
  annotate("text", x = 38, y = 55, label = expression(rho == -0.446 ~ "; p = 0.014"), color='red', parse = FALSE) +
  scale_y_continuous(limit=c(55, 85))




# ** MDA Coverage vs EVI (t-1) ** ------

# Correlation test
cor.test(emm$EVI_t1, emm$allthree,
         use = "complete.obs", method = "spearman") # 0.141713; p-value = 0.4534

# Plot coverage
ggplot(data=emm, aes(x=EVI_t1, y=allthree)) +
  geom_point() +
  theme_minimal() +
  xlab('Enhanced Vegetation Index') +
  ylab('Median Coverage (%))') +
  annotate("text", x = 3700, y = 55, label = expression(rho == 0.141 ~ "; p = 0.45"), color='red', parse = FALSE) +
  scale_y_continuous(limit=c(55, 85))





# ** MDA Coverage vs HF walk time ** ------

# Correlation test
cor.test(emm$hf_walk_time_mean, emm$allthree,
         use = "complete.obs", method = "spearman") # -0.4608367; p-value = 0.01038

# Plot coverage
ggplot(data=emm, aes(x=hf_walk_time_mean, y=allthree)) +
  geom_point() +
  theme_minimal() +
  xlab('Time in minutes') +
  ylab('Median Coverage (%))') +
  annotate("text", x = 300, y = 55, label = expression(rho == -0.461 ~ "; p = 0.010"), color='red', parse = FALSE) +
  scale_y_continuous(limit=c(55, 85))



# ** MDA Coverage vs HF motorized time ** ------

# Correlation test
cor.test(emm$hf_motorized_time_mean, emm$allthree,
         use = "complete.obs", method = "spearman") # -0.5181313; p-value = 0.00379

# Plot coverage
ggplot(data=emm, aes(x=hf_motorized_time_mean, y=allthree)) +
  geom_point() +
  theme_minimal() +
  xlab('Time in minutes') +
  ylab('Median Coverage (%))') +
  annotate("text", x = 40, y = 55, label = expression(rho == -0.518 ~ "; p = 0.004"), color='red', parse = FALSE) +
  scale_y_continuous(limit=c(55, 85))




