#--------------------------------------------------------------#
#-Damage among species in the sensitivity simulations----------#
#--------------------------------------------------------------#

# Damage fraction of the species for each hurricane category in the
# simulations in which species differ in their sensitivity to hurricanes.
# The damage of species i is logistic(logit(d) + sigma * z_i), where d is
# the damage of the category in the main simulations, z_i follows a standard
# normal distribution and sigma = 0.25. For each category, the table has the
# damage of the main simulations (the median among species), the mean among
# species and the interval with 95% of the species.
#
# Inputs:  none (damage of each category as in src/aux_functions.jl and
#          sigma as in scripts/03_simulations/sensitivity_simulations_damage.jl)
# Outputs: tables/sensitivity_damage_ranges.csv

library(here)

#--------------------------------------------------------------#
#-Damage of each category and sigma----------------------------#
#--------------------------------------------------------------#

# Damage fraction of each Saffir-Simpson category in the main simulations
damage <- c("Category 1"=0.1, "Category 2"=0.2, "Category 3"=0.3,
            "Category 4"=0.6, "Category 5"=0.8)

# Standard deviation of the damage among species, on the logit scale
sigma <- 0.25

#--------------------------------------------------------------#
#-Damage among species for one category------------------------#
#--------------------------------------------------------------#

# Mean of the damage among species and limits of the interval with 95% of
# the species, for a category with damage d. The mean is the integral of the
# damage over the normal distribution of the sensitivities.
# Returns a data frame with one row.
damage_range <- function(d, sigma) {

  mean_damage <- integrate(function(z) plogis(qlogis(d) + sigma * z) * dnorm(z),
                           lower=-Inf, upper=Inf)$value

  data.frame(damage=d,
             mean=mean_damage,
             lower_95=plogis(qlogis(d) + sigma * qnorm(0.025)),
             upper_95=plogis(qlogis(d) + sigma * qnorm(0.975)))
}

damage_ranges <- do.call(rbind, lapply(damage, damage_range, sigma=sigma))
damage_ranges <- data.frame(category=names(damage), sigma=sigma,
                            round(damage_ranges, 3), row.names=NULL)

dir.create(here("tables"), showWarnings=FALSE, recursive=TRUE)
write.csv(damage_ranges, here("tables", "sensitivity_damage_ranges.csv"), row.names=FALSE)

print(damage_ranges)
