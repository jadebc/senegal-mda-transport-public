############################################################
# Senegal MDA transportability analysis

# Figure/table of transported estimates and covariates, 2021
# Figure 6
############################################################
rm(list=ls())
source(paste0(here::here(), "/0-config.R"))
library(sf)
library(purrr)
library(forcats)
library(cowplot)

# load trial data ----------------------------------------------------------
d <- readRDS(paste0(data_path, "analysis-data-all-monthly.RDS")) %>%
  filter(year==2021 & month>=7) %>%
  mutate(log_pop_density = log(pop_density),
         log_sw_t0 = log(sw_t0+0.01),
         log_sw_t1 = log(sw_t1+0.01),
         log_sw_t2 = log(sw_t2+0.02)) %>%
  mutate(age_u10 = case_when(
    S==1 ~ (avgpop_under10_2021/avgpop_2021)*100,
    S==0 ~ age_under_5_percent + age_5_to_9_percent
  ))

res <- readRDS(paste0(results_path,"DR2_estimate_GID4.RDS")) %>%
  filter(!is.na(DR2_reduction)) %>%
  dplyr::select(-c(reduction_median_bs, reduction_mean_bs, reduction_lb_bs, reduction_ub_bs))

# propensity score by pop dens
pS_list <- readRDS(paste0(results_path,"DR2_pS_GID4.RDS"))

# Combine dataframes, filter out NULL or empty elements, and elements with only one row
pS_df <- pS_list %>%
  keep(~!is.null(.x) && nrow(.x) > 0) %>%
  imap_dfr(~mutate(.x, element = .y)) %>%
  group_by(element) %>%
  filter(n() > 1) %>%
  ungroup()

low_pS <- filter(pS_df, pS < 0.75) %>%
  dplyr::select(element) %>%
  distinct() %>% pull()

# get GID area names
GID_names <- d %>%
  mutate(NAME_4 = ifelse(NAME_4=="Missirah" & NAME_1=="Tambacounda", "Missirah (Tambacounda)", NAME_4)) %>%
  filter(!is.na(NAME_4)) %>%
  dplyr::select(NAME_4, GID_4) %>% distinct()

plot_df <- left_join(res, GID_names, by = c("label" = "GID_4")) %>%
  # filter out low PS
  filter(!label %in% low_pS)

# Create an ordered factor based on this arrangement
plot_df <- plot_df %>%
  mutate(NAME_4 = fct_reorder(NAME_4, DR2_reduction),
         GID_4 = fct_reorder(label, DR2_reduction)) %>%
  mutate(NAME_4 = as.character(NAME_4)) %>%
  mutate(NAME_4 = ifelse(NAME_4=="Dinguiraye" & label=="SEN.2.1.1.2_1", "Dinguiraye (Diourbel)", NAME_4)) %>%
  mutate(NAME_4 = ifelse(NAME_4=="Dinguiraye" & label=="SEN.7.2.3.1_1", "Dinguiraye (Kolda)", NAME_4))


# load bootstrap results
bs = readRDS(paste0(data_path, "/Bootstrap/2021_combined.RDS")) %>%
  rename(lb = reduction_lb_bs,
  ub = reduction_ub_bs)


# write function to make indicators for whether each covariate was included
# in any of the models for a given GID  ----------------------------------------------------------
get_covariates = function(results, data, GID){
  df = data %>% filter(GID_4==GID)
  res = results %>% filter(label==GID)
  covs_S = trimws(strsplit(res$cov_Smod, ",")[[1]])
  covs_OM1 = trimws(strsplit(res$OM1_covs, ",")[[1]])
  covs_OM0 = trimws(strsplit(res$OM0_covs, ",")[[1]])
  covs = unique(c(covs_S, covs_OM1, covs_OM0))

  df = df %>% mutate(
    temp_mean_Night_t0_cov = ifelse("temp_mean_Night_t0" %in% covs, 1, 0),
    temp_mean_Day_t0_cov = ifelse("temp_mean_Day_t0" %in% covs, 1, 0),
    temp_mean_Night_t1_cov = ifelse("temp_mean_Night_t1" %in% covs, 1, 0),
    temp_mean_Day_t1_cov = ifelse("temp_mean_Day_t1" %in% covs, 1, 0),
    temp_mean_Night_t2_cov = ifelse("temp_mean_Night_t2" %in% covs, 1, 0),
    temp_mean_Day_t2_cov = ifelse("temp_mean_Day_t2" %in% covs, 1, 0),
    precip_min_t1_cov = ifelse("precip_min_t1" %in% covs, 1, 0),
    precip_mean_t1_cov = ifelse("precip_mean_t1" %in% covs, 1, 0),
    precip_max_t1_cov = ifelse("precip_max_t1" %in% covs, 1, 0),
    precip_min_t2_cov = ifelse("precip_min_t2" %in% covs, 1, 0),
    precip_mean_t2_cov = ifelse("precip_mean_t2" %in% covs, 1, 0),
    precip_max_t2_cov = ifelse("precip_max_t2" %in% covs, 1, 0),
    EVI_t1_cov = ifelse("EVI_t1" %in% covs, 1, 0),
    EVI_t2_cov = ifelse("EVI_t2" %in% covs, 1, 0),
    age_cov = ifelse("age_u10" %in% covs, 1, 0)
  )

  return(df)
}




GID_list = as.list(unique(res$label))
df = lapply(GID_list, get_covariates, data = d, results = res) %>% bind_rows()  %>%
  mutate(NAME_4 = as.character(NAME_4)) %>%
  mutate(NAME_4 = ifelse(NAME_4=="Dinguiraye" & GID_4=="SEN.2.1.1.2_1", "Dinguiraye (Diourbel)", NAME_4)) %>%
  mutate(NAME_4 = ifelse(NAME_4=="Dinguiraye" & GID_4=="SEN.7.2.3.1_1", "Dinguiraye (Kolda)", NAME_4))



# calculate standard deviation of covariates --------------------------------
all_data = df %>%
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
    age_sd = sd(age_u10, na.rm=T)
  )

# calculate mean of covariates within S and GID 4
s1_data = df %>% filter(S==1) %>%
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
    age = mean(age_u10, na.rm=T)
  )


s0_data = df %>% filter(S==0) %>%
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
    age = mean(age_u10, na.rm=T)
  )

# convert from long to wide by S
# gid4_data_wide <- pivot_wider(gid4_data, names_from = S, values_from = c(temp_min_Night_t1:elevation))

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
    age_diff = (age - s1_data$age) / all_data$age_sd

  )

# categorize standardized mean difference --------------------------------
categorize_smd = function(var){
  case_when(
    var < -2 ~ "< -2",
    var >= -2 & var < -1 ~ "-2 to -1",
    var >= -1 & var < -0.5 ~ "-1 to -0.5",
    var >= -0.5 & var < -0.25 ~ "-0.5 to -0.25",
    var ==0 ~ "0",
    var >= -0.25 & var < 0 ~ "-0.25 to 0",
    var > 0 & var < 0.25 ~ "0 to 0.25",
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
s0_data$age_diff_cat = categorize_smd(s0_data$age_diff)

s0_data2 = left_join(s0_data, df %>%
                       dplyr::select(NAME_4, temp_mean_Night_t0_cov:age_cov) %>% distinct(),
                     by = "NAME_4") %>%
  filter(GID_4 %in% plot_df$label)

s0_data2 = s0_data2%>% ungroup() %>%
  dplyr::select(NAME_4, temp_mean_Night_t0_cov:age_cov) %>%
  pivot_longer(cols = temp_mean_Night_t0_cov:age_cov,
                                 names_to = "variable", values_to = "cov_value") %>%
  mutate(variable =  sub("_cov$", "", variable))


# pivot to long, only keep NAME_4, GID_4, and diff variables
s0_data_long <- s0_data %>%
  ungroup() %>%
  dplyr::select(NAME_4, GID_4, temp_mean_Night_t0_diff_cat:age_diff_cat) %>%
  pivot_longer(cols = temp_mean_Night_t0_diff_cat:age_diff_cat, names_to = "variable", values_to = "value") %>%
  filter(GID_4 %in% plot_df$label) %>%
  mutate(var_label = case_when(
    variable == "age_diff_cat" ~ "% age < 10 years",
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
    "< -2", "-2 to -1", "-1 to -0.5", "-0.5 to -0.25", "-0.25 to 0", "0", "0 to 0.25", "0.25 to 0.5", "0.5 to 1", "1 to 2", "> 2"
  ))) %>%
  mutate(variable =  sub("_diff_cat$", "", variable)) %>%
  mutate(NAME_4 = as.character(NAME_4)) %>%
  mutate(NAME_4 = ifelse(NAME_4=="Dinguiraye" & GID_4=="SEN.2.1.1.2_1", "Dinguiraye (Diourbel)", NAME_4)) %>%
  mutate(NAME_4 = ifelse(NAME_4=="Dinguiraye" & GID_4=="SEN.7.2.3.1_1", "Dinguiraye (Kolda)", NAME_4))

plot_df2 = left_join(s0_data_long, s0_data2, by =c("NAME_4","variable")) %>%
  mutate(value2 = as.character(value)) %>%
  mutate(value2 = ifelse(cov_value==0, "Not included", value2)) %>%
  mutate(value2= factor(value2, levels =c(
    "< -2", "-2 to -1", "-1 to -0.5", "-0.5 to -0.25","-0.25 to 0", "0", "0 to 0.25", "0.25 to 0.5",
    "0.5 to 1", "1 to 2", "> 2","Not included"
  )))

# Create the order based on DR2_reduction
ordered_names <- plot_df %>%
  arrange(DR2_reduction, NAME_4) %>%
  pull(NAME_4) %>%
  unique()

# Apply DR2_reduction order to plot_df
plot_df <- plot_df %>%
  mutate(NAME_4 = factor(NAME_4, levels = ordered_names))

plot_bs_df = left_join(plot_df, bs, by = "label")

# impute bounds for plot for extreme values
plot_bs_df = plot_bs_df %>%
  mutate(truncated = ifelse(lb < -2 | ub > 1, "yes", "no")) %>%
  mutate(lb = ifelse(lb < -2, -2, lb),
         ub = ifelse(ub > 1, 1, ub))


DR_plot <- ggplot(plot_bs_df , aes(x = NAME_4, y = DR2_reduction*100)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_hline(yintercept = 55, linetype = "solid", color = "black") +
  geom_linerange(aes(ymin = lb*100, ymax = ub*100, col=DR2_reduction*100), linewidth=1) +
  geom_point(aes(fill = DR2_reduction*100), size = 4, col="black", shape=21, stroke=0.2) +
  geom_point(aes(x=NAME_4, y = -200),data=plot_bs_df %>% filter(truncated=="yes"),
             size = 2, col="black", shape=8) +
  scale_y_continuous(breaks = seq(-200, 100, 50)) +
  theme_minimal() +
  ylab("% reduction in incidence") +
  xlab("Commune") +

  scale_fill_gradientn(
    name = "% Reduction in\nincidence",
    colors = rev(c("#e1e36b", "#a8c65b", "#5da349", "#3d8a4a","#07868c", "#0d5cd4")),
    values = scales::rescale(c(10, 40, 55, 60, 70)),
    na.value = "gray",
    limits = c(10, 70),
    breaks = seq(10, 70, by = 10),
    labels = c("10", "20", "30", "40", "50", "60", "70"),
    oob = scales::squish
  ) +
  scale_color_gradientn(
    name = "% Reduction in\nincidence",
    colors = rev(c("#e1e36b", "#a8c65b", "#5da349", "#3d8a4a","#07868c", "#0d5cd4")),
    values = scales::rescale(c(10, 40, 55, 60, 70)),
    na.value = "gray",
    limits = c(10, 70),
    breaks = seq(10, 70, by = 10),
    labels = c("10", "20", "30", "40", "50", "60", "70"),
    oob = scales::squish
  ) +
  ggtitle("b)") +
  theme(legend.position = "right",
        legend.title.position = "top",
        axis.title.x = element_blank(),
        axis.text.x = element_text(angle=90, hjust=1))

# Apply DR2_reduction order to plot_df
plot_df2 <- plot_df2 %>%
  mutate(NAME_4 = factor(NAME_4, levels = ordered_names)) %>%
  # reverse factor order
  mutate(var_label = forcats::fct_rev(var_label))

covariate_plot <- ggplot(plot_df2, aes(y = NAME_4, x = var_label)) +
  geom_point(aes(fill=value2), size =4, col = "black", shape=21, stroke=0.2) +
  scale_fill_manual("Standardized\nmean difference",
                    values = c(
                      "#1872ab","#3391cc", "#74bbe8",
                      "#abdaf7",
                      "#d7eefc",
                      "#fce39f","#e6c15e",
                      "#d6a92d",
                      "white")) +
  ggtitle("a)") +
  theme_minimal() +
  coord_flip() +
  theme(
    legend.position = "right",
    axis.text.x = element_blank(),
    axis.title.x = element_blank()
  ) +
  xlab("")

DR_plot <- DR_plot + theme(axis.text.x = element_text(hjust = 1))

combined_plot <- plot_grid(
  covariate_plot,
  plot_grid(NULL, DR_plot, ncol = 2, rel_widths = c(0.081, 1)),
  align = 'v',
  axis = 'r',
  rel_heights = c(2, 2),
  ncol = 1
)

ggsave(combined_plot, filename = paste0(figure_path, "plot-covariates-results_2021.pdf"),
       width = 17.5, height = 8, units = "in")


