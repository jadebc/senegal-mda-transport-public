library(doParallel)
library(doRNG)
library(tictoc)
library(dplyr)
library(readstata13)
library(MASS)
library(pscl)
library(geosphere)
library(lubridate)
library(future)
library(future.apply)
library(sp)
library(readxl)
library(assertthat)
library(tidyr)
library(caret)
library(glmnet)
library(tibble)
library(gridExtra)
library(lmtest)
library(caret)
library(stats)

trial_data1_path <- paste0("YOUR_FILE_PATH", "Senegal MDA - 2020-2022 Incidence Data for Transportability analysis.xlsx")
trial_data2_path <- paste0("YOUR_FILE_PATH", "2024_1002_Senegal MDA - Incidence data aggregated by village and by all trial years (2020-2022).dta")
trial_data3_path <- paste0("YOUR_FILE_PATH", "2024_0319_Senegal MDA Village-level data with covariates.dta")

data_path = "YOUR_FILE_PATH"
shapefile_path <- "YOUR_FILE_PATH"

results_path = paste0(here::here(), "/4-results/")
figure_path = paste0(here::here(), "/5-figures-tables/")

source(paste0(here::here(), "/0-base-functions.R"))
