###################################################
# Senegal MDA transportability analysis
# Figure of effect modification results
# compares incidence ratios stratified by modifier levels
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
         lb_red = 1-CI_Upper)

plot_data_gid <- plot_df %>%
  filter(level == "Above Median") %>%
  filter(Variable %in% c("SEN.12.4.1.1_1",
                         "SEN.12.4.1.2_1",
                         "SEN.12.4.3.3_1",
                         "SEN.12.4.3.2_1")) %>%
  mutate(gid4 = factor(Variable,
                       levels = c("SEN.12.4.1.1_1",
                                  "SEN.12.4.1.2_1",
                                  "SEN.12.4.3.3_1",
                                  "SEN.12.4.3.2_1"),
                       labels = c("Koussanar",
                                  "Sinthiou Maleme",
                                  "Netteboulou",
                                  "Missirah")))

shift = 200

# impute lower bound for plotting purposes for extreme lb
plot_data_gid$lb_red[plot_data_gid$lb_red < -1]
plot_data_gid$lb_red = ifelse(plot_data_gid$lb_red < -1, -1, plot_data_gid$lb_red)

plot_gid = ggplot(plot_data_gid, aes(x=forcats::fct_rev(gid4), y=Coef_red*100+shift)) +
  geom_hline(yintercept=0+shift, linetype="dashed", color = "black") +
  geom_point( stat="identity", position=position_dodge(.5), size=2) +
  geom_errorbar(aes(ymin=lb_red*100+shift, ymax=ub_red*100+shift), width=.2, position=position_dodge(.5)) +
  scale_shape_manual("", values = c(19, 1)) +
  # scale_y_log10()+
  scale_y_log10(
                labels = c(-2, -1.5, -1, -0.75, -0.5, -0.25, 0, 0.5, 1)*100,
                breaks = c(-2, -1.5, -1, -0.75, -0.5, -0.25, 0, 0.5, 1)*100+shift) +
  facet_wrap(~year, nrow = 1, ncol = 2) +
  ylab("% Reduction in Incidence") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1,vjust = 0.5, size=12),
        axis.text.y = element_text(size=12),
        legend.title = element_blank(),
        legend.position = "bottom",
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.title.x = element_text(size = 10),
        axis.title.y = element_blank(),
        legend.text = element_text(size=12),
        strip.text = element_blank(),
        plot.margin = margin(10, 20, 10, 10),
        plot.title = element_text(size = 12, hjust = 0.5),
        panel.border = element_rect(color = "black", fill = NA, size = 0.5)) +
  coord_flip() +
  ggtitle("Communes")


# Other Effect Modifiers
plot_data_sub = plot_df %>%
  rename("modifier" = "Variable") %>%
  # subset to covariates for main paper figure
  filter(modifier %in% c(
    "temp_min_Night_t1", "temp_min_Day_t1",
    "temp_mean_Night_t1", "temp_mean_Day_t1",
    "temp_max_Night_t1", "temp_max_Day_t1",
    "precip_min_t1", "precip_mean_t1", "precip_max_t1",
    "EVI_t2",
    "pop_density", "malaria_prevalence", "elevation","hf_walk_time","hf_motorized_time",
    "age_u10", "nighttimelight"
  )) %>%
  mutate(nice_label = case_when(
    modifier == "temp_min_Night_t1" ~ "Min. Temp. (Night)",
    modifier == "temp_min_Day_t1" ~ "Min. Temp. (Day)",
    modifier == "temp_mean_Night_t1" ~ "Mean Temp. (Night)",
    modifier == "temp_mean_Day_t1" ~ "Mean Temp. (Day)",
    modifier == "temp_max_Night_t1" ~ "Max. Temp. (Night)",
    modifier == "temp_max_Day_t1" ~ "Max. Temp. (Day)",
    modifier == "precip_min_t1" ~ "Min. Precip.",
    modifier == "precip_mean_t1" ~ "Mean Precip.",
    modifier == "precip_max_t1" ~ "Max. Precip.",
    modifier == "EVI_t2" ~ "Enhanced vegetation index",
    modifier == "pop_density" ~ "Population density",
    modifier == "malaria_prevalence" ~ "Malaria prevalence",
    modifier == "elevation" ~ "Elevation",
    modifier == "hf_walk_time" ~ "Health facility walk time",
    modifier == "hf_motorized_time" ~ "Health facility motorized time",
    modifier == "age_u10" ~ "% age under 10 years old",
    modifier == "nighttimelight" ~ "Nighttime lights"
  )) %>%
  mutate(group = case_when(
    modifier %in% c("temp_min_Night_t1", "temp_min_Day_t1",
                    "temp_mean_Night_t1", "temp_mean_Day_t1",
                    "temp_max_Night_t1", "temp_max_Day_t1") ~ "Temperature",
    modifier %in% c("precip_min_t1", "precip_mean_t1", "precip_max_t1") ~ "Precipitation",
    modifier %in% c("sw_t2") ~ "Surface water",
    modifier %in% c("evi_t2") ~ "Enhanced vegetative index",
    modifier %in% c("pop_density") ~ "Population density",
    modifier %in% c("malaria_prevalence") ~ "Malaria prevalence",
    modifier %in% c("elevation") ~ "Elevation",
    modifier %in% c("hf_walk_time") ~ "Health facility commute time walk",
    modifier %in% c("hf_motorized_time") ~ "Health facility commute time motor",
    modifier %in% c("% age under 10 years old") ~ "Age under 10 years old",
    modifier == "nighttimelight" ~ "Nighttime lights"
  )) %>%
  mutate(level = factor(level, levels = c("Above Median", "Below Median")))

make_plot =  function(data, lowcolor, highcolor, shift=200){
  ggplot(data, aes(x=nice_label, y=Coef_red*100+shift, color = level)) +
    geom_hline(yintercept=0+shift, linetype="dashed", color = "black") +
    geom_point(aes(col=level, shape=level), stat="identity", position=position_dodge(.5), size=2) +
    geom_errorbar(aes(ymin=lb_red*100+shift, ymax=ub_red*100+shift), width=.2, position=position_dodge(.5)) +
    scale_shape_manual("", values = c(19, 1)) +
    scale_color_manual("",values= c(highcolor, lowcolor)) +
    scale_y_log10(limits =c(-2.1*100+shift,1*100+shift),
                  labels = c(-2, -1, -0.75, -0.5, -0.25, 0, 0.5, 1, 2)*100,
                  breaks = c(-2, -1, -0.75, -0.5, -0.25, 0, 0.5, 1, 2)*100+shift) +
    ylab("% Reduction in Incidence") +
    facet_wrap(~year, nrow = 1, ncol = 2) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size=12),
          axis.text.y = element_text(size=12),
          legend.title = element_blank(),
          legend.position = "bottom",
          panel.grid.major.y = element_blank(),
          panel.grid.minor.y = element_blank(),
          axis.title.x = element_text(size = 10),
          axis.title.y = element_blank(),
          legend.text = element_text(size=12),
          strip.text = element_blank(),
          plot.margin = margin(10, 20, 10, 10),
          plot.title = element_text(size = 12, hjust = 0.5),
          panel.border = element_rect(color = "black", fill = NA, size = 0.5)) +
    coord_flip()
}

plot_em_temp <- make_plot(data=plot_data_sub %>% filter(group == "Temperature") %>%
                            mutate(nice_label = case_when(
                              nice_label == "Min. Temp. (Day)" ~ "Daytime minimum",
                              nice_label == "Mean Temp. (Day)" ~ "Daytime mean",
                              nice_label == "Max. Temp. (Day)" ~ "Daytime maximum",
                              nice_label == "Min. Temp. (Night)" ~ "Nighttime minimum",
                              nice_label == "Mean Temp. (Night)" ~ "Nighttime mean",
                              nice_label == "Max. Temp. (Night)" ~ "Nighttime maximum"
                            )) %>%
                            mutate(nice_label = factor(nice_label, levels = c(
                              "Daytime minimum", "Daytime mean", "Daytime maximum",
                              "Nighttime minimum", "Nighttime mean", "Nighttime maximum"
                            ))) ,
                          highcolor = "#a35202", lowcolor= "#d1a579") +
  theme(legend.position="none") +
  ggtitle("Temperature")


plot_em_precip <- make_plot(plot_data_sub %>% filter(group == "Precipitation") %>%
                              mutate(nice_label = case_when(
                                nice_label == "Min. Precip." ~ "Minimum",
                                nice_label == "Mean Precip." ~ "Mean",
                                nice_label == "Max. Precip." ~ "Maximum"
                              )) ,
                            highcolor = "#064ca1", lowcolor= "#7ca0cc") +
  theme(legend.position="none")+
  ggtitle("Precipitation")


plot_em_other <- make_plot(plot_data_sub %>% filter(!group %in% c("Temperature", "Precipitation")),
                           highcolor = "#48494a", lowcolor= "#b3b4b5")+
  ggtitle("Other")


library(gridExtra)
library(grid)

# Create blank grobs
blank1 <- rectGrob(gp = gpar(fill = "white", col =NA))
blank2 <- rectGrob(gp = gpar(fill = "white", col =NA))
blank3 <- rectGrob(gp = gpar(fill = "white", col =NA))
blank4 <- rectGrob(gp = gpar(fill = "white", col =NA))

# Arrange plots with blank grobs
plot_all <- grid.arrange(
  arrangeGrob(blank1, plot_gid, ncol = 2, widths = c(0.11, 0.8)),
  arrangeGrob(blank2, plot_em_temp, ncol = 2, widths = c(0.135, 0.92)),
  arrangeGrob(blank3, plot_em_precip, ncol = 2, widths = c(0.185, 0.79)),
  arrangeGrob(blank4, plot_em_other, ncol = 2, widths = c(0, 0.99)),
  ncol = 1,
  heights = c(2,1.7, 2, 3.5)
)

ggsave(paste0(figure_path, "plot-em-combined.pdf"),
       plot_all, width=7, height=9)
