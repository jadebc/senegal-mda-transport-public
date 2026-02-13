############################################################
# Senegal MDA transportability

# Compare malaria prevalence measured at baseline in the
# study to MAP estimated prevalence

# Appendix 16
############################################################

rm(list=ls())
source(paste0(here::here(), "/0-config.R"))

d <- readRDS(paste0(data_path, "analysis-data-all-monthly.RDS")) %>%
  dplyr::select(Village, S, malaria_prevalence, malariaprevalence) %>%
  distinct() %>%
  mutate(malaria_prevalence=malaria_prevalence*100)

d <- d %>% filter(S==1)

# scatter plot
plot_A= ggplot(d, aes(x= malaria_prevalence, y = malariaprevalence)) +
  geom_point(alpha=0.5, shape=21, fill="blue") +
  geom_point(shape=1) +
  theme_minimal() +
  xlab("Predicted malaria prevalence\n(Malaria Atlas Project)") +
  ylab("Observed malaria prevalence") +
  ggtitle("a)")

# histogram of MAP prevalence
plot_B = ggplot(d, aes(x=malaria_prevalence)) +
  geom_histogram(fill="gray",col="black",binwidth=0.75) +
  theme_minimal() +
  ylab("Count") +
  xlab("Predicted malaria prevalence\n(Malaria Atlas Project)") +
  coord_cartesian(xlim=c(0,45), ylim=c(0,30)) +
  scale_x_continuous(breaks=seq(0,45,5),
                     labels=seq(0,45,5)) +
  ggtitle("b)")

# histogram of observed prevalence
plot_C = ggplot(d, aes(x=malariaprevalence)) +
  geom_histogram(fill="gray",col="black",binwidth=0.75) +
  theme_minimal() +
  ylab("Count") +
  xlab("Observed malaria prevalence\n") +
  coord_cartesian(xlim=c(0,45), ylim=c(0,30)) +
  scale_x_continuous(breaks=seq(0,45,5),
                     labels=seq(0,45,5)) +
  ggtitle("c)")

final_plot <- grid.arrange(plot_A, plot_B, plot_C, nrow=1)

# Save the final plot
ggsave(
  filename = paste0(figure_path, "plot-malaria-prev-comparison.pdf"),
  plot = final_plot,
  width = 8, height = 3
)
