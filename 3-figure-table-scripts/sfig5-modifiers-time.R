###################################################
# Senegal MDA transportability analysis
# Temporal figure of effect modifiers

# Appendix 5
###################################################

rm(list=ls())
library(reshape2)

source(paste0(here::here(), "/0-config.R"))
merged_data <- readRDS(paste0(data_path, "analysis-data-all-monthly.RDS")) %>%
  filter(year %in% c(2021, 2022) & month %in% c(7:12))

trial <- merged_data %>% filter(S==1)
nontrial <- merged_data %>% filter(S==0)

res = readRDS(paste0(results_path,"DR2_estimate_GID4.RDS")) %>%
  filter(!is.na(DR2_reduction))

d = nontrial %>%
  filter(GID_4 %in% res$label) %>%
  group_by(GID_4, year, month) %>%
  summarise(precip_mean_t1 = mean(precip_mean_t1, na.rm=T),
            EVI_t1 = mean(EVI_t1, na.rm=T),
            temp_mean_Day_t0 = mean(temp_mean_Day_t0, na.rm=T),
            temp_mean_Night_t0 = mean(temp_mean_Night_t0, na.rm=T)) %>%
  ungroup() %>%
  mutate(month_year = ymd(paste(year, month, "01", sep = "-")))

dlong = melt(d, id.vars = c("GID_4", "year", "month", "month_year")) %>%
  mutate(variable = case_when(
    variable == "precip_mean_t1" ~ "Total monthly\nPrecipitation (mm)",
    variable == "EVI_t1" ~ "Enhanced vegetation index",
    variable == "temp_mean_Day_t0" ~ "Temperature (day) (C)",
    variable == "temp_mean_Night_t0" ~ "Temperature (night) (C)"
  ))

trial_summary = trial %>% group_by(year, month) %>%
  summarise(precip_mean_t1 = mean(precip_mean_t1, na.rm=T),
            EVI_t1 = mean(EVI_t1, na.rm=T),
            temp_mean_Day_t0 = mean(temp_mean_Day_t0, na.rm=T),
            temp_mean_Night_t0 = mean(temp_mean_Night_t0, na.rm=T)) %>%
  ungroup() %>%
  mutate(month_year = ymd(paste(year, month, "01", sep = "-")))

triallong = melt(trial_summary, id.vars = c("year", "month", "month_year")) %>%
  mutate(variable = case_when(
    variable == "precip_mean_t1" ~ "Total monthly\nPrecipitation (mm)",
    variable == "EVI_t1" ~ "Enhanced vegetation index",
    variable == "temp_mean_Day_t0" ~ "Temperature (day) (C)",
    variable == "temp_mean_Night_t0" ~ "Temperature (night) (C)"
  ))


# dlongmean = dlong %>% group_by(year, month_year, variable) %>%
  # summarise(value = mean(value, na.rm=T))

plot2021 = ggplot(dlong %>% filter(year==2021), aes(x=month_year, y = value)) +
  geom_line(aes(col=GID_4, group = GID_4), alpha=0.85) +
  geom_line(data=triallong %>% filter(year==2021), aes(x=month_year, y = value), col="black", linewidth=1) +
  facet_wrap(~variable, scales = "free", nrow=1) +
  theme_minimal() +
  theme(legend.position="None",
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        strip.background = element_blank(),
        plot.title = element_text(size=11),
        panel.grid.minor.x = element_blank()) +
  ggtitle("a) Intervention year (2021)")

plot2022 = ggplot(dlong %>% filter(year==2022), aes(x=month_year, y = value)) +
  geom_line(aes(col=GID_4, group = GID_4), alpha=0.85) +
  geom_line(data=triallong %>% filter(year==2022), aes(x=month_year, y = value), col="black", linewidth=1) +
  facet_wrap(~variable, scales = "free", nrow=1) +
  theme_minimal() +
  theme(legend.position="None",
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        strip.background = element_blank(),
        plot.title = element_text(size=11),
        panel.grid.minor.x = element_blank())+
  ggtitle("b) Post-intervention year (2022)")

bothplot = grid.arrange(plot2021, plot2022, nrow=2)

ggsave(bothplot, filename=paste0(figure_path, "plot-modifiers-time.pdf"),
       width=8, height=4)

# numbers for in text
dlong$value[dlong$variable=="Temperature (day) (C)"] %>% summary()
dlong$value[dlong$variable=="Temperature (night) (C)"] %>% summary()

triallong$value[triallong$variable=="Temperature (day) (C)"] %>% summary()
triallong$value[triallong$variable=="Temperature (night) (C)"] %>% summary()
