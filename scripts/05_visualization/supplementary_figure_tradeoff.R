#--------------------------------------------------------------#
#-Supplementary figure: mutualistic trade-off of the islands---#
#--------------------------------------------------------------#

# Estimate the mutualistic trade-off (delta) from the interaction records of
# each island network, following Rohr et al. (2014, Science 345:1253497), and
# compare it with the value used in the simulations (delta = 0.5). The number
# of records of an interaction, divided by the degrees of its plant and its
# bird, is taken as proportional to the interaction strength. Delta is minus
# the slope of the log of this ratio on the log of the degree, fitted to
# plants and birds together with one intercept for each. With delta = 0 every
# partner brings the same benefit, and with delta = 1 the total benefit does
# not depend on the number of partners.
#
# Inputs:  src/multi_pol/B_<island>.csv
#          src/multi_sd/S_<island>.csv
# Outputs: tables/tradeoff_estimates.csv
#          figures/supplementary_figure_tradeoff.png, .pdf and .svg

library(here)
library(data.table)
library(ggplot2)
library(ggpubr)
library(patchwork)
library(dplyr)

source(here("src", "island_labels.R"))
source(here("src", "figure_helpers.R"))

# Trade-off used in the simulations
delta_model <- 0.5

#--------------------------------------------------------------#
#-Interaction records of the two layers------------------------#
#--------------------------------------------------------------#

# Non-zero interactions of one layer of one island, with one row per
# interaction and side (plant or bird). y is the log of the number of records
# divided by the degrees of the plant and the bird, and x is the log of the
# degree of the species on that side. Degrees are counted within the layer.
interaction_table <- function(island, folder, prefix, layer) {

  records <- fread(here("src", folder, paste0(prefix, island, ".csv")))
  m <- as.matrix(records[, -1])

  k_plant <- rowSums(m > 0)
  k_bird <- colSums(m > 0)
  idx <- which(m > 0, arr.ind=TRUE)

  strength <- log(m[idx] / (k_plant[idx[, 1]] * k_bird[idx[, 2]]))

  rbind(
    data.frame(island=island, layer=layer, side="plant", y=strength,
               x=log(k_plant[idx[, 1]])),
    data.frame(island=island, layer=layer, side="bird", y=strength,
               x=log(k_bird[idx[, 2]]))
  )
}

interactions <- bind_rows(lapply(names(island_names), function(island) {
  bind_rows(
    interaction_table(island, "multi_pol", "B_", "Pollination"),
    interaction_table(island, "multi_sd", "S_", "Seed dispersal")
  )
}))

#--------------------------------------------------------------#
#-Trade-off of each island and of all islands together---------#
#--------------------------------------------------------------#

# Trade-off of one set of interactions: minus the slope of y on x, with its
# 95% confidence interval. intercepts is the term with the intercepts of the
# model. Returns NA when the degrees do not vary within plants and birds, as
# in a layer with a single bird.
fit_tradeoff <- function(d, intercepts) {

  fit <- lm(as.formula(paste("y ~", intercepts, "+ x")), data=d)
  n_interactions <- nrow(d) / 2

  if (is.na(coef(fit)["x"])) {
    return(data.frame(delta=NA, lower=NA, upper=NA, n_interactions=n_interactions))
  }

  ci <- confint(fit, "x")

  data.frame(delta=-coef(fit)[["x"]], lower=-ci[2], upper=-ci[1],
             n_interactions=n_interactions)
}

# One estimate per island and layer, with one intercept for plants and one
# for birds
island_estimates <- interactions %>%
  group_by(island, layer) %>%
  group_modify(~fit_tradeoff(.x, "side")) %>%
  ungroup() %>%
  mutate(island=unname(island_names[island]))

# One estimate per layer with all islands together, with the intercepts of
# plants and birds of each island
pooled_estimates <- interactions %>%
  group_by(layer) %>%
  group_modify(~fit_tradeoff(.x, "interaction(island, side)")) %>%
  ungroup() %>%
  mutate(island="All islands")

estimates <- bind_rows(island_estimates, pooled_estimates)

dir.create(here("tables"), showWarnings=FALSE, recursive=TRUE)
fwrite(estimates, here("tables", "tradeoff_estimates.csv"))

#--------------------------------------------------------------#
#-Colors and theme---------------------------------------------#
#--------------------------------------------------------------#

# Green for the pollination layer and rust for the seed-dispersal layer, as
# in Figure 2
pal_layer <- c("Pollination"="#2f9d75", "Seed dispersal"="#d8843a")
ink <- "#243238"

# One row per island, from Trinidad (south) at the bottom to Saba (north) at
# the top, and the estimate of all islands together below them
estimates <- estimates %>%
  mutate(y=if_else(island == "All islands", 0, as.numeric(match(island, island_order)))) %>%
  filter(!is.na(delta))

# Same x axis in the two panels, wide enough for all confidence intervals
x_limits <- range(c(estimates$lower, estimates$upper)) + c(-0.05, 0.05)

#--------------------------------------------------------------#
#-Panels: trade-off of each layer------------------------------#
#--------------------------------------------------------------#

# Draw the estimates of one layer: a point and its 95% confidence interval
# for each island, and a larger diamond for all islands together. The dashed
# line is the trade-off used in the simulations. Returns a ggplot object.
plot_tradeoff <- function(layer_name, show_islands=TRUE) {

  layer_color <- pal_layer[[layer_name]]
  islands <- estimates %>% filter(layer == layer_name, y > 0)
  pooled <- estimates %>% filter(layer == layer_name, y == 0)

  p <- ggplot() +
    geom_vline(xintercept=0, color="grey70", linewidth=0.4) +
    geom_vline(xintercept=delta_model, color=ink, linetype="dashed", linewidth=0.6) +
    geom_hline(yintercept=0.5, color="grey80", linewidth=0.4) +
    geom_segment(data=islands, aes(x=lower, xend=upper, y=y, yend=y),
                 color=layer_color, alpha=0.45, linewidth=0.8) +
    geom_point(data=islands, aes(x=delta, y=y),
               shape=21, fill=layer_color, color="black", size=3.2) +
    geom_segment(data=pooled, aes(x=lower, xend=upper, y=y, yend=y),
                 color=layer_color, linewidth=1.6) +
    geom_point(data=pooled, aes(x=delta, y=y),
               shape=23, fill=layer_color, color="black", size=4.8) +
    geom_text(data=pooled, aes(x=lower, y=y, label=sprintf("%.2f", delta)),
              color=ink, hjust=1.45, size=4.4) +
    annotate("text", x=delta_model, y=length(island_order) + 0.85,
             label="delta == 0.5~~(model)", parse=TRUE, color=ink,
             hjust=-0.06, size=4.2) +
    scale_x_continuous(limits=x_limits) +
    scale_y_continuous(breaks=c(0, seq_along(island_order)),
                       labels=c("All islands", island_order),
                       limits=c(-0.6, length(island_order) + 1.1), expand=c(0, 0)) +
    labs(x=expression(paste("Mutualistic trade-off (", delta, ")")), y=NULL,
         title=layer_name) +
    theme_pubr(base_size=14) +
    theme(plot.title=element_text(color=layer_color, face="bold", size=15),
          axis.text=element_text(color=ink),
          axis.title=element_text(color=ink),
          plot.margin=margin(8, 12, 8, 8))

  if (!show_islands) p <- p + theme(axis.text.y=element_blank())

  return(p)
}

p1.1 <- plot_tradeoff("Pollination")
p1.2 <- plot_tradeoff("Seed dispersal", show_islands=FALSE)

#--------------------------------------------------------------#
#-Assemble and save the figure---------------------------------#
#--------------------------------------------------------------#

figure_tradeoff <- (p1.1 | p1.2) +
  plot_annotation(tag_levels="a") &
  theme(plot.tag=element_text(face="bold", size=18, color=ink))

save_figure(figure_tradeoff, "supplementary_figure_tradeoff", width=10, height=6.5)
print(figure_tradeoff)
