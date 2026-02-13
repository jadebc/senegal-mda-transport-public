############################################################
# Senegal MDA transportability analysis

# Plot the probability of trial participation for each area
# stratifying by observed participation

# Appendix 8
############################################################

rm(list=ls())
source(paste0(here::here(), "/0-config.R"))
library(purrr)
library(ggridges)
library(forcats)
library(sf)

# load transportability results
transported_GIDs <- readRDS(paste0(results_path,"DR2_estimate_GID4.RDS")) %>%
  pull(label)

# load estimated probability of trial selection
pS_list <- readRDS(paste0(results_path,"DR2_pS_GID4.RDS"))

# Combine dataframes, filter out NULL or empty elements, and elements with only one row
combined_df <- pS_list %>%
  keep(~!is.null(.x) && nrow(.x) > 0) %>%
  imap_dfr(~mutate(.x, element = .y)) %>%
  group_by(element) %>%
  filter(n() > 1) %>%
  ungroup() %>%
  mutate(S = ifelse(S == 0, "Non-trial commune", "Trial clusters"))

low_pS <- filter(combined_df, pS < 0.75) %>%
  dplyr::select(element) %>%
  distinct() %>% pull()

filtered_df <- combined_df %>% filter(!element %in% low_pS)

# Convert S to a factor
  filtered_df$S <- as.factor(filtered_df$S)

# Load shapefile for Communes
SEN_Adm_4 = readRDS(paste0(data_path, "SEN_Adm_4.RDS"))
SEN_Adm_4_sf = st_as_sf(SEN_Adm_4)

# for each element, calculate the percentage of non-trial commune observations
# that fall within the range for trial clusters
pS_S1_range <- filtered_df %>%
  filter(S=="Trial clusters") %>%
  group_by(element, S) %>%
  summarise(min_S1_pS = min(pS),
            max_S1_pS = max(pS), .groups = 'drop') %>%
  dplyr::select(element, min_S1_pS, max_S1_pS)

pS_S0_common_support <- filtered_df %>%
  filter(S=="Non-trial commune") %>%
  left_join(pS_S1_range, by = "element") %>%
  mutate(within_S1_range = ifelse(pS >= min_S1_pS & pS <= max_S1_pS, 1, 0)) %>%
  group_by(element) %>%
  summarise(percent_common_support = mean(within_S1_range)) %>%
  left_join(SEN_Adm_4_sf %>% dplyr::select(GID_4, NAME_4), by = c("element" = "GID_4"))
pS_S0_common_support$geometry=NULL


plot_df <- left_join(filtered_df, pS_S0_common_support, by = "element")  %>%
  droplevels() %>%
  mutate(S = fct_rev(S)) %>%
  mutate(NAME_4 = as.character(NAME_4)) %>%
  mutate(NAME_4 = as.character(NAME_4)) %>%
  mutate(NAME_4 = ifelse(NAME_4=="Dinguiraye" & element=="SEN.2.1.1.2_1", "Dinguiraye (Diourbel)", NAME_4)) %>%
  mutate(NAME_4 = ifelse(NAME_4=="Dinguiraye" & element=="SEN.7.2.3.1_1", "Dinguiraye (Kolda)", NAME_4))

gid_names <- sort(unique(plot_df$NAME_4))


label_data = pS_S0_common_support %>% filter(NAME_4 %in% gid_names[1:60])

# make plots ---------------------------------------------------------------
make_plot <- function(data, label_data){
  plot <- ggplot(data, aes(x = pS, fill = S)) +
  geom_histogram(aes(y = after_stat(density)),
                            alpha = 0.7,
                            position = "identity",
                            bins = 25) +
  facet_wrap(~NAME_4, ncol = 5) +
  geom_text(data = label_data,
            aes(x = Inf, y = Inf,
                label = paste0("% Common Support: ", round(percent_common_support * 100, 1), "%")),
            hjust = 1.5, vjust = 1.1,
            size = 2,
            color = "black",
            inherit.aes = FALSE) +
  scale_fill_manual(values = c("Non-trial commune" = "steelblue", "Trial clusters" = "coral")) +
  labs(x = "Probability of trial participation",
       y = "Density") +
  theme_minimal() +
  theme(
    strip.text = element_text(size = 8, margin = margin(2, 2, 2, 2)),
    axis.text = element_text(size = 7),
    axis.title = element_text(size = 10),
    legend.position = "bottom",
    panel.spacing = unit(0.5, "lines"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(linewidth=0.2),
    panel.border = element_rect(colour = "#6f706f", fill=NA, linewidth=0.1),
    plot.title = element_text(size = 12, hjust = 0.5),
    legend.title = element_blank()
  )
  return(plot)
}

ps_plot1 <- make_plot(data = plot_df %>% filter(NAME_4 %in% gid_names[1:60]) %>% droplevels(),
                      label_data = pS_S0_common_support %>% filter(NAME_4 %in% gid_names[1:60]))
ggsave(ps_plot1, filename = paste0(figure_path, "plot-pS1.pdf"), width = 9, height = 12)

ps_plot2 <- make_plot(data = plot_df %>% filter(NAME_4 %in% gid_names[61:length(gid_names)]) %>% droplevels(),
                      label_data = pS_S0_common_support %>% filter(NAME_4 %in% gid_names[61:length(gid_names)]))
ggsave(ps_plot2, filename = paste0(figure_path, "plot-pS2.pdf"), width = 9, height = 12)
