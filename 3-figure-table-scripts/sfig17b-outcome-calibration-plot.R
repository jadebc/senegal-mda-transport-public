############################################################
# Senegal MDA trial transportability

# DR2 (doubly robust with normalized weights) script
# Adapted from Dahabreh et al., 2019 Stat Med

# Appendix 17, Figure 4
############################################################

rm(list=ls())
source(paste0(here::here(), "/0-config.R"))

#prevent using scientific notations
options(scipen = 999)

# load trial data ----------------------------------------------------------
d <- readRDS(paste0(data_path, "Submitted/analysis-data-all-monthly.RDS")) %>%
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

s1_data_A1 = d %>% filter(S==1 & arm=="MDA" & year==2021)
s1_data_A0 = d %>% filter(S==1 & arm=="SMC" & year==2021)

# prepare data matrices for elastic net regression
A1_X_uncorr <- s1_data_A1 %>% dplyr::select(all_of(c("precip_min_t2", "EVI_t1")))
A0_X_uncorr <- s1_data_A0 %>% dplyr::select(all_of(c("precip_min_t2", "temp_mean_Day_t1", "temp_mean_Day_t2")))

# when there is only one covariate, a dummy variable column is added
# to ensure the X parameter in glmnet() is a matrix with >= 2 columns
if (ncol(A1_X_uncorr) == 1) {
  A1_X_input <- as.matrix(cbind(A1_X_uncorr, dummy = 1))
} else {
  A1_X_input <- as.matrix(A1_X_uncorr)
}

if (ncol(A0_X_uncorr) == 1) {
  A0_X_input <- as.matrix(cbind(A0_X_uncorr, dummy = 1))
} else {
  A0_X_input <- as.matrix(A0_X_uncorr)
}

# fit elastic net regression for malaria cases as a function of treatment arm
# and effect modifiers using trial dataset
OM1_mod <- try(cv.glmnet(X <- A1_X_input,
                         Y <- s1_data_A1$numcases,
                         family = quasipoisson(),
                         na.action = na.omit,
                         alpha=0.5,
                         standardize = TRUE,
                         relax = TRUE,
                         lambda =  seq(0.01, 100, length.out = 100)))

# fit elastic net regression for malaria cases as a function of control arm
# and effect modifiers using trial dataset
OM0_mod <- try(cv.glmnet(X <- A0_X_input,
                         Y <- s1_data_A0$numcases,
                         family = quasipoisson(),
                         na.action = na.omit,
                         alpha=0.5,
                         standardize = TRUE,
                         relax = TRUE,
                         lambda =  seq(0.01, 100, length.out = 100)))

# predict malaria cases by arm in the non-trial data
p1 <- predict(OM1_mod, newx = A1_X_input, type = "response", s = "lambda.min")
p0 <- predict(OM0_mod, newx = A0_X_input, type = "response", s = "lambda.min")

# obtain coefficients retained by elastic net regression
coef_OM1 <- get_non_zero_vars(coef(OM1_mod, s = "lambda.min"))
coef_OM0 <- get_non_zero_vars(coef(OM0_mod, s = "lambda.min"))

# obtain number of coefficients retained by elastic net regression
ncov_OM1 <- length(coef_OM1)
ncov_OM0 <- length(coef_OM0)

metrics_OM1 <- extract_quasipoisson_metrics(OM1_mod, "Treatment", A1_X_input, s1_data_A1$numcases)
metrics_OM0 <- extract_quasipoisson_metrics(OM0_mod, "Control", A0_X_input, s1_data_A0$numcases)

# calibration plot
s1_data_A1$p1 = p1
s1_data_A0$p0 = p0

calib_1 <- ggplot(s1_data_A1, aes(x=p1, y=numcases) ) +
  geom_point(fill="#a68417", color="black", shape =21, size=3, alpha=0.5) +
  geom_abline(slope=1, intercept=0, linetype="dashed", color="black") +
  labs(
    title = "a) Treatment Arm",
    y = "Observed Malaria Cases",
    x = "Predicted Malaria Cases") +
  theme_bw()

calib_0 <- ggplot(s1_data_A0, aes(x=p1, y=numcases) ) +
  geom_point(fill="#256999", color="black", shape =21, size=3, alpha=0.5) +
  geom_abline(slope=1, intercept=0, linetype="dashed", color="black") +
  labs(
    title = "b) Control Arm",
    y = "Observed Malaria Cases",
    x = "Predicted Malaria Cases") +
  theme_bw()


combined_plot <- grid.arrange(calib_1, calib_0, ncol=2)

ggsave(combined_plot, filename = paste0(figure_path, "/plot-OM-calibration.pdf"),
       width = 8.5, height = 3)




