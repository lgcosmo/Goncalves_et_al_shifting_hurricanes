#--------------------------------------------------------------#
#-Tables of the manuscript-------------------------------------#
#--------------------------------------------------------------#

# Build the Extended Data Tables of the manuscript and the Supplementary
# Tables that come from our analyses, each saved under the name it has in
# the manuscript. Extended Data Tables are numbered in the order in which
# the main text cites them:
#   1. Network structure of each island
#   2. Linear model of global network integration on island biogeography
#   3. Coefficients of the pSEM
#   4. Network tolerance to escalated hurricane regimes
#   5. Hurricanes of each category on each island
#   6. PCA of network structure
# Supplementary Tables S1 and S2 (primers), S4 (island descriptors) and S5
# (the hurricanes of Extended Data Table 5) do not come from these scripts.
#
# Inputs:  src/multi_pol/B_<island>.csv
#          src/multi_sd/S_<island>.csv
#          src/Island_index.csv
#          src/empirical_lambdas.csv
#          src/empirical_pmfs.csv
#          data/main_summary/macro_structure.csv
#          data/main_summary/pca_loadings.csv
#          data/main_summary/pca_scores.csv
#          data/main_summary/island_data.csv
#          data/main_summary/main_summary_metrics_lambda.csv
#          data/main_summary/main_summary_metrics_pmf.csv
#          tables/sem_coefficients_clean.csv
#          tables/sensitivity_damage_ranges.csv
# Outputs: tables/extended_data_table_1_network_structure.csv
#          tables/extended_data_table_2_linear_model_pca.csv
#          tables/extended_data_table_3_sem_coefficients.csv
#          tables/extended_data_table_4_network_tolerance.csv
#          tables/extended_data_table_5_hurricane_events.csv
#          tables/extended_data_table_6_pca_loadings.csv
#          tables/supplementary_table_3_damage_ranges.csv

library(here)
library(tidyverse)

source(here("src", "island_labels.R"))

dir.create(here("tables"), showWarnings=FALSE, recursive=TRUE)

#--------------------------------------------------------------#
#-Island data shared by the tables-----------------------------#
#--------------------------------------------------------------#

islands <- names(island_names)

island_index <- read_csv(here("src", "Island_index.csv"), show_col_types=FALSE)
macro        <- read_csv(here("data", "main_summary", "macro_structure.csv"), show_col_types=FALSE)
pca_scores   <- read_csv(here("data", "main_summary", "pca_scores.csv"), show_col_types=FALSE)
emp_lambdas  <- read_csv(here("src", "empirical_lambdas.csv"), show_col_types=FALSE)
emp_pmfs     <- read_csv(here("src", "empirical_pmfs.csv"), show_col_types=FALSE)

# Name and type of each island, from south to north
island_key <- tibble(network=islands, island=unname(island_names)) %>%
  left_join(island_index %>% select(network, type), by="network")

#--------------------------------------------------------------#
#-Extended Data Table 1: network structure of each island------#
#--------------------------------------------------------------#

# Read one layer of one island as a matrix of records, with plants in rows
# and birds in columns.
read_layer <- function(island, folder, prefix) {
  layer <- read.csv(here("src", folder, paste0(prefix, island, ".csv")), check.names=FALSE)
  records <- as.matrix(layer[, -1, drop=FALSE])
  rownames(records) <- layer[[1]]
  return(records)
}

# Species, records and dual-role species of one island. A species is counted
# when it has at least one interaction, and it is dual-role when it interacts
# in both layers. Returns a tibble with one row.
describe_network <- function(island) {

  B <- read_layer(island, "multi_pol", "B_")
  S <- read_layer(island, "multi_sd", "S_")

  pol_plants <- rownames(B)[rowSums(B) > 0]
  pol_birds  <- colnames(B)[colSums(B) > 0]
  sd_plants  <- rownames(S)[rowSums(S) > 0]
  sd_birds   <- colnames(S)[colSums(S) > 0]

  tibble(network=island,
         plant_species=length(union(pol_plants, sd_plants)),
         bird_species=length(union(pol_birds, sd_birds)),
         pollination_interactions=sum(B > 0),
         seed_dispersal_interactions=sum(S > 0),
         pollination_records=sum(B),
         seed_dispersal_records=sum(S),
         dual_role_plants=length(intersect(pol_plants, sd_plants)),
         dual_role_birds=length(intersect(pol_birds, sd_birds)))
}

network_structure <- map_dfr(islands, describe_network)

# Scores of each island on the two PCA axes
table_1 <- island_key %>%
  left_join(network_structure, by="network") %>%
  left_join(pca_scores, by="network") %>%
  transmute(island, type, plant_species, bird_species,
            pollination_interactions, seed_dispersal_interactions,
            pollination_records, seed_dispersal_records,
            dual_role_plants, dual_role_birds,
            global_integration_pc1=round(global_integration, 2),
            pollination_dominance_pc2=round(pollination_dominance, 2))

write_csv(table_1, here("tables", "extended_data_table_1_network_structure.csv"))

#--------------------------------------------------------------#
#-Extended Data Table 2: global integration and biogeography---#
#--------------------------------------------------------------#

# Linear model of global network integration (PC1) on island biogeography,
# as in linear_model_pca.R. The last row has the R-squared and the F test of
# the model.
island_data <- read_csv(here("data", "main_summary", "island_data.csv"), show_col_types=FALSE)

model_pc1 <- lm(global_integration ~ scale(isolation) + scale(log(area)) + scale(elevation) + type,
                data=island_data)
fit <- summary(model_pc1)

term_labels <- c("(Intercept)"="Intercept",
                 "scale(isolation)"="Isolation",
                 "scale(log(area))"="Island area (log)",
                 "scale(elevation)"="Elevation",
                 "typeOceanic"="Island type (oceanic)")

table_2 <- as.data.frame(fit$coefficients) %>%
  rownames_to_column("term") %>%
  transmute(term=unname(term_labels[term]),
            estimate=round(Estimate, 3), std_error=round(`Std. Error`, 3),
            t_value=round(`t value`, 2), p_value=round(`Pr(>|t|)`, 3)) %>%
  add_row(term=sprintf("Model: R2 = %.3f, F(%d, %d) = %.2f, P = %.3f",
                       fit$r.squared, fit$fstatistic[2], fit$fstatistic[3], fit$fstatistic[1],
                       pf(fit$fstatistic[1], fit$fstatistic[2], fit$fstatistic[3], lower.tail=FALSE)))

write_csv(table_2, here("tables", "extended_data_table_2_linear_model_pca.csv"), na="")

#--------------------------------------------------------------#
#-Extended Data Table 3: coefficients of the pSEM--------------#
#--------------------------------------------------------------#

# All directed paths of the pSEM, as written by structural_equation_model.R
table_3 <- read_csv(here("tables", "sem_coefficients_clean.csv"), show_col_types=FALSE) %>%
  filter(path_type == "Directed path") %>%
  select(response, predictor, estimate, std_error, df, statistic, p_value, std_estimate)

write_csv(table_3, here("tables", "extended_data_table_3_sem_coefficients.csv"), na="")

#--------------------------------------------------------------#
#-Extended Data Table 4: network tolerance---------------------#
#--------------------------------------------------------------#

curves_lambda <- read_csv(here("data", "main_summary", "main_summary_metrics_lambda.csv"), show_col_types=FALSE) %>%
  filter(level == "Network")
curves_pmf <- read_csv(here("data", "main_summary", "main_summary_metrics_pmf.csv"), show_col_types=FALSE) %>%
  filter(level == "Network")

# Hurricane frequency at which half of the species of a network went extinct,
# by linear interpolation of its extinction curve. lambda and extinction are
# the points of the curve.
lambda_half <- function(lambda, extinction) {
  ord <- order(lambda)
  lambda <- lambda[ord]
  extinction <- extinction[ord]
  i <- which(extinction >= 0.5)[1]
  lambda[i - 1] + (0.5 - extinction[i - 1]) * (lambda[i] - lambda[i - 1]) / (extinction[i] - extinction[i - 1])
}

tolerance <- curves_lambda %>%
  group_by(network) %>%
  summarise(lambda_50=lambda_half(lambda, extinction_fraction),
            extinction_lambda_0.3=100 * extinction_fraction[which.min(abs(lambda - 0.3))],
            .groups="drop") %>%
  left_join(curves_pmf %>%
              filter(intensity == 1) %>%
              transmute(network, extinction_shift_1=100 * extinction_fraction),
            by="network")

table_4 <- island_key %>%
  left_join(macro %>% select(network, richness=multi_richness), by="network") %>%
  left_join(emp_lambdas %>% select(network, empirical_lambda=lambda), by="network") %>%
  left_join(tolerance, by="network") %>%
  transmute(island, type, richness, empirical_lambda,
            lambda_50=round(lambda_50, 3),
            extinction_lambda_0.3=round(extinction_lambda_0.3, 1),
            extinction_shift_1=round(extinction_shift_1, 1))

write_csv(table_4, here("tables", "extended_data_table_4_network_tolerance.csv"))

#--------------------------------------------------------------#
#-Extended Data Table 5: hurricanes of each category-----------#
#--------------------------------------------------------------#

# Number of hurricanes of each Saffir-Simpson category in the record of each
# island, with the totals of islands and categories
table_5 <- island_key %>%
  left_join(emp_pmfs %>%
              mutate(Category=str_replace(Category, "Cat_", "category_")) %>%
              pivot_wider(id_cols=network, names_from=Category, values_from=n_category, values_fill=0),
            by="network") %>%
  select(island, type, category_1, category_2, category_3, category_4, category_5) %>%
  mutate(total=category_1 + category_2 + category_3 + category_4 + category_5)

table_5 <- bind_rows(table_5,
                     table_5 %>%
                       summarise(island="Total", type="", across(category_1:total, sum)))

write_csv(table_5, here("tables", "extended_data_table_5_hurricane_events.csv"))

#--------------------------------------------------------------#
#-Extended Data Table 6: PCA of network structure--------------#
#--------------------------------------------------------------#

loading_labels <- c(multi_lambda1="Leading eigenvalue, multilayer",
                    pol_lambda1="Leading eigenvalue, pollination",
                    sd_lambda1="Leading eigenvalue, seed dispersal",
                    prop_dual_species="Proportion of dual-role species",
                    prop_dual_interactions="Proportion of dual-role interactions")

# Loadings of the five descriptors, as written by calculate_pca.R
pca_loadings <- read_csv(here("data", "main_summary", "pca_loadings.csv"), show_col_types=FALSE) %>%
  filter(descriptor %in% names(loading_labels))

# Variance explained by the first two axes: eigenvalues of the correlation
# matrix of the five descriptors, as a percentage of their sum
eigenvalues <- eigen(cor(macro[, names(loading_labels)]))$values
variance <- 100 * eigenvalues[1:2] / sum(eigenvalues)

table_6 <- pca_loadings %>%
  mutate(descriptor=unname(loading_labels[descriptor]),
         across(c(PC1, PC2), ~round(.x, 3))) %>%
  add_row(descriptor="Variance explained (%)",
          PC1=round(variance[1], 1), PC2=round(variance[2], 1)) %>%
  add_row(descriptor="Cumulative variance (%)",
          PC1=round(variance[1], 1), PC2=round(sum(variance), 1))

write_csv(table_6, here("tables", "extended_data_table_6_pca_loadings.csv"))

#--------------------------------------------------------------#
#-Supplementary Table S3: damage among species-----------------#
#--------------------------------------------------------------#

# As written by sensitivity_damage_ranges.R
table_s3 <- read_csv(here("tables", "sensitivity_damage_ranges.csv"), show_col_types=FALSE)

write_csv(table_s3, here("tables", "supplementary_table_3_damage_ranges.csv"))

message("Saved: six Extended Data Tables and one Supplementary Table in tables/")
