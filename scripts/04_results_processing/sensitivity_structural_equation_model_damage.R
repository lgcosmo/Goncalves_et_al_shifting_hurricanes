#--------------------------------------------------------------#
#-Sensitivity of the pSEM to the damage among species----------#
#--------------------------------------------------------------#

# Refit the two persistence submodels of the pSEM for the simulations in
# which all species have the same damage (sigma of 0, main simulations) and
# for those in which species differ in their sensitivity to hurricanes
# (sigma of 0.25). Only these two submodels use the simulations: the
# submodels of the PCA axes and of the role metrics do not change with
# sigma. Predictors, transformations and random effects are those of
# structural_equation_model.R. All variables are standardized within each
# sigma, so the estimates are standardized coefficients. P-values come from
# F tests with Kenward-Roger degrees of freedom, as in piecewiseSEM.
#
# Inputs:  data/main_summary/sensitivity_damage_persistence.csv
#          data/main_summary/species_roles.csv
#          data/main_summary/island_data.csv
#          src/bodymass.csv
# Outputs: tables/sensitivity_damage_sem_coefficients.csv

library(here)
library(tidyverse)
library(lme4)
library(car)
library(piecewiseSEM)

#--------------------------------------------------------------#
#-Load persistence, role metrics, island and body-mass data----#
#--------------------------------------------------------------#

persistence   <- read_csv(here("data", "main_summary", "sensitivity_damage_persistence.csv"), show_col_types=FALSE)
species_roles <- read_csv(here("data", "main_summary", "species_roles.csv"),                 show_col_types=FALSE)
island_data   <- read_csv(here("data", "main_summary", "island_data.csv"),                   show_col_types=FALSE)
bodymass      <- read_csv(here("src", "bodymass.csv"),                                       show_col_types=FALSE) %>%
  mutate(species_clean=str_to_lower(species))

# Only birds enter the pSEM. One row per sigma, species and island, with
# persistence under intensity (persistence_pmf) and under frequency
# (persistence_lambda) side by side.
sem_data <- persistence %>%
  select(sigma, network, species_id, scenario, persistence) %>%
  pivot_wider(names_from=scenario, values_from=persistence, names_prefix="persistence_") %>%
  rename_with(tolower, starts_with("persistence_")) %>%
  inner_join(species_roles %>%
               filter(species_set == "Animal") %>%
               select(network, species_id, mpc, z_pollination, z_dispersal),
             by=c("network", "species_id")) %>%
  left_join(island_data %>%
              select(network, island, type, area, elevation, isolation,
                     global_integration, pollination_dominance),
            by="network") %>%
  mutate(species_clean=str_to_lower(species_id)) %>%
  left_join(bodymass, by="species_clean")

#--------------------------------------------------------------#
#-Fit the two persistence submodels for one sigma--------------#
#--------------------------------------------------------------#

# Names of the predictors in the manuscript. The coefficient of island type
# is the difference between oceanic and continental islands.
predictor_names <- c(
  PC1_sc="Global network integration",
  PC2_sc="Pollination topological dominance",
  mpc="Multilayer participation coefficient",
  z_pollination="Pollination layer degree (z-score)",
  z_dispersal="Seed-dispersal layer degree (z-score)",
  bm_avg="Body mass",
  typeOceanic="Island type (oceanic)",
  area_sc="Island area",
  elev_sc="Elevation",
  isol_sc="Isolation distance"
)

response_names <- c(
  persistence_lambda="Persistence under hurricane frequency",
  persistence_pmf="Persistence under hurricane intensity"
)

# bobyqa optimizer with a large number of evaluations, as in the main pSEM
ctrl <- lmerControl(optimizer="bobyqa", optCtrl=list(maxfun=200000))

# Fit one persistence submodel. data has the standardized variables of one
# sigma and response is the name of the response. Returns a tibble with the
# estimate, standard error, F test and marginal R-squared of the model.
fit_persistence <- function(data, response) {

  model <- lmer(as.formula(paste(response, "~ PC1_sc + PC2_sc +",
                                 "mpc + z_pollination + z_dispersal + bm_avg +",
                                 "type + area_sc + elev_sc + isol_sc + (1 | species_id)")),
                data=data, control=ctrl)

  estimates <- as.data.frame(summary(model)$coefficients) %>%
    rownames_to_column("term") %>%
    filter(term != "(Intercept)") %>%
    transmute(term, estimate=Estimate, std_error=`Std. Error`)

  # F tests with Kenward-Roger degrees of freedom. Island type has one row
  # in the test and one coefficient (oceanic), so the names match after
  # renaming it.
  tests <- as.data.frame(Anova(model, test.statistic="F")) %>%
    rownames_to_column("term") %>%
    transmute(term=if_else(term == "type", "typeOceanic", term),
              statistic=`F`, p_value=`Pr(>F)`)

  estimates %>%
    left_join(tests, by="term") %>%
    mutate(response=unname(response_names[response]),
           predictor=unname(predictor_names[term]),
           marginal_r2=rsquared(model)$Marginal) %>%
    select(response, predictor, estimate, std_error, statistic, p_value, marginal_r2)
}

# Standardize the variables of one sigma, as in the main pSEM, and fit the
# two submodels. Returns the coefficients of both.
fit_sigma <- function(data) {

  sem_df <- data %>%
    mutate(
      area_sc            = as.numeric(scale(log(area))),
      elev_sc            = as.numeric(scale(elevation)),
      isol_sc            = as.numeric(scale(isolation)),
      PC1_sc             = as.numeric(scale(global_integration)),
      PC2_sc             = as.numeric(scale(pollination_dominance)),
      mpc                = as.numeric(scale(mpc)),
      z_pollination      = as.numeric(scale(z_pollination)),
      z_dispersal        = as.numeric(scale(z_dispersal)),
      bm_avg             = as.numeric(scale(log(bm_avg))),
      persistence_pmf    = as.numeric(scale(persistence_pmf)),
      persistence_lambda = as.numeric(scale(persistence_lambda)),
      type               = as.factor(type),
      species_id         = as.factor(species_id)
    ) %>%
    as.data.frame()

  bind_rows(fit_persistence(sem_df, "persistence_lambda"),
            fit_persistence(sem_df, "persistence_pmf"))
}

#--------------------------------------------------------------#
#-Coefficients for the two values of sigma---------------------#
#--------------------------------------------------------------#

sem_coefficients <- sem_data %>%
  group_by(sigma) %>%
  group_modify(~fit_sigma(.x)) %>%
  ungroup()

dir.create(here("tables"), showWarnings=FALSE, recursive=TRUE)
write_csv(sem_coefficients, here("tables", "sensitivity_damage_sem_coefficients.csv"))

# Estimates by sigma, one column per sigma
sem_coefficients %>%
  mutate(estimate=round(estimate, 2)) %>%
  select(response, predictor, sigma, estimate) %>%
  pivot_wider(names_from=sigma, values_from=estimate) %>%
  as.data.frame() %>%
  print()

message("Saved: tables/sensitivity_damage_sem_coefficients.csv")
