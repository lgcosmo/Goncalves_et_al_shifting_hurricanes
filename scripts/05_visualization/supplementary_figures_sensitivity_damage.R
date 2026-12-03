#--------------------------------------------------------------#
#-Supplementary figures: sensitivity to damage among species---#
#--------------------------------------------------------------#

# Draw the three main results of the paper for the simulations in which all
# species have the same damage (sigma of 0, main text) and for those in which
# species differ in their sensitivity to hurricanes (sigma of 0.25). The
# first figure compares the empirical networks with null models I and II
# (z-scores of the fraction of species extinct). The second figure shows the
# extinction curves of the islands under increasing hurricane frequency and
# intensity. The third figure shows the standardized coefficients of the two
# persistence submodels of the pSEM.
#
# Inputs:  data/main_summary/sensitivity_damage_null_comparison.csv
#          data/main_summary/sensitivity_damage_extinction_curves.csv
#          data/main_summary/island_data.csv
#          tables/sensitivity_damage_sem_coefficients.csv
# Outputs: figures/supplementary_figure_sensitivity_damage_null,
#          figures/supplementary_figure_sensitivity_damage_extinction and
#          figures/supplementary_figure_sensitivity_damage_sem, each as .png,
#          .pdf and .svg

library(here)
library(data.table)
library(ggplot2)
library(ggpubr)
library(patchwork)
library(dplyr)
library(viridisLite)

source(here("src", "island_labels.R"))
source(here("src", "figure_helpers.R"))

#--------------------------------------------------------------#
#-Load the sensitivity summaries-------------------------------#
#--------------------------------------------------------------#

null_comparison <- fread(here("data", "main_summary", "sensitivity_damage_null_comparison.csv")) %>%
  mutate(island=factor(island_names[island], levels=island_order))

curves <- fread(here("data", "main_summary", "sensitivity_damage_extinction_curves.csv")) %>%
  mutate(island=factor(island_names[network], levels=island_order))

sem_coefficients <- fread(here("tables", "sensitivity_damage_sem_coefficients.csv"))

island_types <- fread(here("data", "main_summary", "island_data.csv")) %>%
  transmute(island=unname(island_names[network]), type, isolation=as.numeric(isolation))

# Sigma of the main text
main_sigma <- 0
sigmas <- sort(unique(curves$sigma))

# Label of each sigma above its panel
sigma_labels <- setNames(
  paste0("sigma=='", format(sigmas, nsmall=2), "'",
         ifelse(sigmas == main_sigma, "~~(main~text)", "")),
  sigmas
)

#--------------------------------------------------------------#
#-Colors and theme---------------------------------------------#
#--------------------------------------------------------------#

ink <- "#253238"

# Island colors as in Figure 3: warm for the continental islands and the
# viridis scale for the oceanic islands, ordered by isolation
continental_islands <- island_types %>% filter(type == "Continental") %>%
  arrange(isolation) %>% pull(island)
oceanic_islands <- island_types %>% filter(type == "Oceanic") %>%
  arrange(isolation) %>% pull(island)

continental_cols <- c("#B2182B", "#EE8532")
names(continental_cols) <- continental_islands
oceanic_cols <- viridis(length(oceanic_islands), begin=0.10, end=0.92)
names(oceanic_cols) <- oceanic_islands
island_cols <- c(continental_cols, oceanic_cols)[island_order]

# Color scale of the islands. Each panel shows the legend of one island type,
# and patchwork collects the two legends below the figure.
scale_color_island <- function(islands, legend_title, legend_rows) {
  scale_color_manual(
    values=island_cols, breaks=islands, name=legend_title,
    guide=guide_legend(nrow=legend_rows, byrow=TRUE,
                       override.aes=list(linewidth=1.6, alpha=1, shape=NA))
  )
}

# Theme of all panels, based on theme_pubr
theme_sensitivity <- function(base_size=14) {
  theme_pubr(base_size=base_size) +
    theme(axis.text=element_text(color=ink),
          axis.title=element_text(color=ink),
          strip.background=element_blank(),
          strip.text=element_text(color=ink, size=base_size),
          plot.title=element_text(color=ink, face="bold", size=base_size + 1),
          legend.title=element_text(size=11, face="bold"),
          legend.text=element_text(size=10),
          plot.margin=margin(8, 12, 8, 8))
}

# Legends of the two island types side by side below a figure
legend_below <- theme(legend.position="bottom", legend.direction="horizontal",
                      legend.box="horizontal", legend.margin=margin(0, 0, 0, 0),
                      legend.spacing.x=unit(0.6, "cm"),
                      legend.key.width=unit(0.70, "cm"),
                      legend.key.height=unit(0.35, "cm"),
                      plot.tag=element_text(face="bold", size=18, color=ink))

#--------------------------------------------------------------#
#-Figure 1: empirical networks against the null models---------#
#--------------------------------------------------------------#

# Green for null model I (bird species) and orange for null model II
# (interactions), as in Extended Data Figure 1
pal_model <- c("I"="#1f7a5c", "II"="#d8843a")
model_labels <- c("I"="Null model I (bird species)", "II"="Null model II (interactions)")

# One row per island, from Trinidad (south) at the bottom to Saba (north) at
# the top, with the two null models offset within the row. Filled points are
# the islands in which the empirical and null extinctions differ (95%
# confidence interval of the difference).
null_comparison <- null_comparison %>%
  mutate(y=as.numeric(island) + if_else(model == "I", 0.18, -0.18),
         point_fill=if_else(differs, pal_model[model], "white"))

n_islands <- length(island_order)

# z-scores of the fraction of species extinct, one panel per sigma. Each
# line goes from the null expectation (zero) to the empirical z-score.
figure_null <- ggplot(null_comparison, aes(y=y, color=model)) +
  geom_hline(yintercept=seq(1.5, n_islands - 0.5), color="grey92", linewidth=0.35) +
  geom_vline(xintercept=0, color=ink, linewidth=0.5) +
  geom_segment(aes(x=0, xend=z_score, yend=y), linewidth=0.8, alpha=0.75) +
  geom_point(aes(x=z_score, fill=point_fill), shape=21, size=2.6, stroke=0.9) +
  facet_wrap(~sigma, nrow=1, labeller=as_labeller(sigma_labels, label_parsed)) +
  scale_color_manual(values=pal_model, labels=model_labels, name=NULL,
                     guide=guide_legend(override.aes=list(fill=pal_model, linewidth=0))) +
  scale_fill_identity() +
  scale_x_continuous(breaks=seq(-10, 0, by=5)) +
  scale_y_continuous(breaks=seq_len(n_islands), labels=island_order,
                     limits=c(0.5, n_islands + 0.5), expand=c(0, 0)) +
  labs(x="Empirical departure from null model (z-score)", y=NULL) +
  theme_sensitivity(base_size=13) +
  theme(legend.position="bottom", legend.text=element_text(size=12),
        panel.spacing.x=unit(1.0, "lines"))

save_figure(figure_null, "supplementary_figure_sensitivity_damage_null", width=7.5, height=5.6)

#--------------------------------------------------------------#
#-Figure 2: extinction curves of the islands-------------------#
#--------------------------------------------------------------#

# Extinction curves of one scenario, one panel per sigma and one line per
# island. x_col is the column with lambda or with the intensity shift.
# Returns a ggplot object.
plot_curves <- function(scenario_name, x_col, x_lab, legend_islands, legend_title, legend_rows) {

  data <- curves %>% filter(scenario == scenario_name)
  data$x <- data[[x_col]]

  ggplot(data, aes(x=x, y=extinction_fraction, group=island, color=island)) +
    geom_line(linewidth=0.7, alpha=0.95) +
    facet_wrap(~sigma, nrow=1, labeller=as_labeller(sigma_labels, label_parsed)) +
    scale_color_island(legend_islands, legend_title, legend_rows) +
    scale_y_continuous(limits=c(0, 1), breaks=c(0, 0.5, 1)) +
    labs(x=x_lab, y="Fraction of species extinct") +
    theme_sensitivity(base_size=13) +
    theme(panel.spacing.x=unit(0.9, "lines"))
}

p2.1 <- plot_curves("Lambda", "lambda", "Hurricane frequency (hurricanes per year)",
                    continental_islands, "Continental", legend_rows=2) +
  scale_x_continuous(breaks=c(0, 0.4, 0.8))
p2.2 <- plot_curves("PMF", "intensity", "Shift in hurricane intensity",
                    oceanic_islands, "Oceanic", legend_rows=3) +
  scale_x_continuous(breaks=c(0, 0.5, 1))

figure_extinction <- (p2.1 / p2.2) +
  plot_layout(guides="collect") +
  plot_annotation(tag_levels="a") &
  legend_below

save_figure(figure_extinction, "supplementary_figure_sensitivity_damage_extinction", width=7.5, height=7.8)

#--------------------------------------------------------------#
#-Figure 3: coefficients of the persistence submodels----------#
#--------------------------------------------------------------#

# Predictors from island biogeography to species, with the names of Figure 4
predictor_labels <- c(
  "Isolation distance"="Island isolation",
  "Island area"="Island area",
  "Elevation"="Island elevation",
  "Island type (oceanic)"="Island type (oceanic)",
  "Global network integration"="Global network integration",
  "Pollination topological dominance"="Pollination topological dominance",
  "Pollination layer degree (z-score)"="Pollination layer degree",
  "Seed-dispersal layer degree (z-score)"="Dispersal layer degree",
  "Multilayer participation coefficient"="Multilayer participation",
  "Body mass"="Body mass"
)

# The two values of sigma are offset within the row of each predictor, with
# the main text at the top
sem_coefficients <- sem_coefficients %>%
  mutate(predictor=factor(predictor_labels[predictor], levels=rev(unname(predictor_labels))),
         sigma_label=factor(format(sigma, nsmall=2)),
         significant=p_value < 0.05,
         y=as.numeric(predictor) - (match(sigma, sigmas) - 1.5) * 0.30)

# One color per sigma
pal_sigma <- viridis(length(sigmas), begin=0.05, end=0.90, direction=-1)
names(pal_sigma) <- levels(sem_coefficients$sigma_label)

# Filled points are the coefficients with P < 0.05
sem_coefficients <- sem_coefficients %>%
  mutate(point_fill=if_else(significant, pal_sigma[as.character(sigma_label)], "white"))

# Coefficients of one persistence submodel: one row per predictor and one
# point per sigma. Returns a ggplot object.
plot_coefficients <- function(response_name, panel_title, show_predictors=TRUE) {

  data <- sem_coefficients %>% filter(response == response_name)
  n_predictors <- nlevels(sem_coefficients$predictor)

  p <- ggplot(data, aes(x=estimate, y=y)) +
    geom_hline(yintercept=seq(1.5, n_predictors - 0.5), color="grey90", linewidth=0.4) +
    geom_vline(xintercept=0, color=ink, linewidth=0.5) +
    geom_point(aes(color=sigma_label, fill=point_fill),
               shape=21, size=2.6, stroke=0.9) +
    scale_color_manual(values=pal_sigma, name=expression(sigma),
                       guide=guide_legend(nrow=1, override.aes=list(fill=pal_sigma))) +
    scale_fill_identity() +
    scale_x_continuous(limits=range(sem_coefficients$estimate) + c(-0.08, 0.08)) +
    scale_y_continuous(breaks=seq_len(n_predictors), labels=levels(sem_coefficients$predictor),
                       limits=c(0.5, n_predictors + 0.5), expand=c(0, 0)) +
    labs(x="Standardized coefficient on persistence", y=NULL, title=panel_title) +
    theme_sensitivity()

  if (!show_predictors) p <- p + theme(axis.text.y=element_blank())

  return(p)
}

p3.1 <- plot_coefficients("Persistence under hurricane frequency", "Hurricane frequency")
p3.2 <- plot_coefficients("Persistence under hurricane intensity", "Hurricane intensity",
                          show_predictors=FALSE)

figure_sem <- (p3.1 | p3.2) +
  plot_layout(guides="collect") +
  plot_annotation(tag_levels="a") &
  theme(legend.position="bottom", legend.title=element_text(size=13),
        legend.text=element_text(size=11),
        plot.tag=element_text(face="bold", size=18, color=ink))

save_figure(figure_sem, "supplementary_figure_sensitivity_damage_sem", width=11, height=7.5)

print(figure_null)
print(figure_extinction)
print(figure_sem)
