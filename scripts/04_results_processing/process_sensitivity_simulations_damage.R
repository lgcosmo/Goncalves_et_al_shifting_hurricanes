#--------------------------------------------------------------#
#-Processing the sensitivity simulations of the damage---------#
#--------------------------------------------------------------#

# Summarize the simulations in which species differ in their sensitivity to
# hurricanes (standard deviation of the damage among species, sigma, of 0.25
# on the logit scale) in the same way as the main simulations (all species
# with the same damage, sigma of 0): extinction curves of the two hurricane
# scenarios, species persistence (1 - AUC of the extinction curve), and the
# comparison of the empirical networks with null models I and II. The
# summaries of the main simulations are added to each table, so the outputs
# have the two values of sigma.
#
# Inputs:  data/sens_sims_lambda_sigma<sigma>/*.csv
#          data/sens_sims_pmf_sigma<sigma>/*.csv
#          data/sens_sims_null_sigma<sigma>/*.csv
#          data/main_summary/main_summary_metrics_lambda.csv
#          data/main_summary/main_summary_metrics_pmf.csv
#          data/main_summary/main_summary_auc.csv
#          data/main_summary/null_models_comparison.csv
# Outputs: data/main_summary/sensitivity_damage_extinction_curves.csv
#          data/main_summary/sensitivity_damage_persistence.csv
#          data/main_summary/sensitivity_damage_null_comparison.csv

library(data.table)
library(here)
library(parallel)

source(here("src", "aux_functions.R"))

#--------------------------------------------------------------#
#-1. Settings--------------------------------------------------#
#--------------------------------------------------------------#

# Standard deviation of the damage among species in the sensitivity
# simulations, and in the main simulations
sigmas <- c(0.25)
main_sigma <- 0

# Number of parallel workers
n_workers <- max(1, detectCores() - 1)

dir_data <- here("data")
dir_out  <- here("data", "main_summary")

#--------------------------------------------------------------#
#-2. Simulation files------------------------------------------#
#--------------------------------------------------------------#

# Files of one experiment ("lambda", "pmf" or "null") for all values of
# sigma. Folders are named sens_sims_<experiment>_sigma<sigma>, with sigma
# written as in Julia (1.0 and not 1). Returns a data.table with one row per
# file.
list_sim_files <- function(experiment) {

  files <- lapply(sigmas, function(sigma) {

    dir <- file.path(dir_data, paste0("sens_sims_", experiment, "_sigma",
                                      format(sigma, nsmall=1)))

    data.table(experiment=experiment, sigma=sigma,
               file=list.files(dir, pattern="\\.csv$", full.names=TRUE))
  })

  rbindlist(files)
}

files <- rbindlist(lapply(c("lambda", "pmf", "null"), list_sim_files))

message("Simulation files found:")
print(dcast(files, sigma ~ experiment, value.var="file", fun.aggregate=length))

#--------------------------------------------------------------#
#-3. Extinctions in each simulation file-----------------------#
#--------------------------------------------------------------#

# Summarize the simulation file in row i of files. For the two hurricane
# scenarios, the rows of the extinction curve at the network, type and
# species levels. For the null networks, the fraction of species extinct per
# replicate (mean and sd). Returns a data.table with the experiment and the
# sigma of the file.
summarize_file <- function(i, files) {

  if (files$experiment[i] == "null") {
    out <- summarize_extinctions(files$file[i])$network
    out[, network_id := sub("_multilayer_.*$", "", basename(files$file[i]))]
  } else {
    out <- calculate_survival_curve(files$file[i])
  }

  cbind(files[i, .(experiment, sigma)], out)
}

# One data.table thread per worker, to avoid competition for the same cores
cluster <- makeCluster(n_workers)
invisible(clusterEvalQ(cluster, {
  library(data.table)
  setDTthreads(1)
}))
clusterExport(cluster, c("summarize_extinctions", "calculate_survival_curve"))
summaries <- parLapply(cluster, seq_len(nrow(files)), summarize_file, files=files)
stopCluster(cluster)

is_null <- files$experiment == "null"
curves <- rbindlist(summaries[!is_null])
null_networks <- rbindlist(summaries[is_null])

# Lambda is the frequency scenario and PMF the intensity scenario, as in the
# summaries of the main simulations
curves[, scenario := fifelse(experiment == "lambda", "Lambda", "PMF")]

#--------------------------------------------------------------#
#-4. Extinction curves of the networks-------------------------#
#--------------------------------------------------------------#

# Network-level curves of the main simulations
main_curves <- rbindlist(list(
  fread(file.path(dir_out, "main_summary_metrics_lambda.csv"))[, scenario := "Lambda"],
  fread(file.path(dir_out, "main_summary_metrics_pmf.csv"))[, scenario := "PMF"]
))
main_curves[, sigma := main_sigma]

network_curves <- rbindlist(list(curves, main_curves), use.names=TRUE, fill=TRUE)
network_curves <- network_curves[level == "Network",
                                 .(sigma, scenario, network, lambda, intensity,
                                   extinction_fraction)]
setorder(network_curves, sigma, scenario, network, lambda, intensity)

fwrite(network_curves, file.path(dir_out, "sensitivity_damage_extinction_curves.csv"))

#--------------------------------------------------------------#
#-5. Species persistence---------------------------------------#
#--------------------------------------------------------------#

# AUC of the extinction curve of each species, for each sigma and scenario.
# x is lambda in the frequency scenario and the shift in the intensity
# scenario.
species_curves <- curves[level == "Species"]

auc <- rbindlist(lapply(sigmas, function(s) {

  auc_s <- rbindlist(list(
    compute_auc(species_curves[sigma == s & scenario == "Lambda"],
                x_col="lambda", scenario_label="Lambda"),
    compute_auc(species_curves[sigma == s & scenario == "PMF"],
                x_col="intensity", scenario_label="PMF")
  ))

  auc_s[, sigma := s]
}))

# Persistence is 1 - AUC. The table of the main simulations already has it.
auc[, persistence := 1 - auc]

main_auc <- fread(file.path(dir_out, "main_summary_auc.csv"))[level == "Species"]
main_auc[, sigma := main_sigma]

persistence <- rbindlist(list(auc, main_auc), use.names=TRUE, fill=TRUE)
persistence <- persistence[, .(sigma, scenario, network, species_id, type,
                               auc, auc_se, persistence)]
setorder(persistence, sigma, scenario, network, species_id)

fwrite(persistence, file.path(dir_out, "sensitivity_damage_persistence.csv"))

#--------------------------------------------------------------#
#-6. Empirical networks against null models I and II-----------#
#--------------------------------------------------------------#

# Extinctions of the empirical networks under their empirical regime: an
# intensity shift of 0. Standard error from the sd over replicates.
empirical_files <- files[experiment == "pmf" & grepl("pmf0\\.0_tyears", basename(file))]

empirical <- rbindlist(lapply(seq_len(nrow(empirical_files)), function(i) {
  network <- summarize_extinctions(empirical_files$file[i])$network
  network[, .(sigma=empirical_files$sigma[i], island=network,
              empirical=mean_fraction_extinct,
              empirical_se=sd_fraction_extinct / sqrt(n_replicates))]
}))

# Island and null model of each null network, from the name of its file
null_networks[, island := sub("_null_[A-Z0-9-]+_[0-9]{4}$", "", network_id)]
null_networks[, model := sub("^.*_null_([A-Z0-9-]+)_[0-9]{4}$", "\\1", network_id)]

# Mean and sd of each null model on each island over its null networks
null_summary <- null_networks[, .(
  n_null_networks=.N,
  null_mean=mean(mean_fraction_extinct),
  null_sd=sd(mean_fraction_extinct)
), by=.(sigma, island, model)]

# z-score and difference (empirical minus null mean) with its 95% confidence
# interval, as in null_model_comparison.R. Negative values mean fewer
# extinctions in the empirical network.
comparison <- merge(null_summary, empirical, by=c("sigma", "island"))
comparison[, null_se := null_sd / sqrt(n_null_networks)]
comparison[, z_score := fifelse(null_sd > 0, (empirical - null_mean) / null_sd, NA_real_)]
comparison[, difference := empirical - null_mean]
comparison[, se_difference := sqrt(empirical_se^2 + null_se^2)]
comparison[, `:=`(ci_lower=difference - 1.96 * se_difference,
                  ci_upper=difference + 1.96 * se_difference)]
comparison[, differs := ci_lower > 0 | ci_upper < 0]

# Comparison of the main simulations, at the network level
main_comparison <- fread(file.path(dir_out, "null_models_comparison.csv"))
main_comparison <- main_comparison[level == "network" & model %in% unique(comparison$model)]
main_comparison[, sigma := main_sigma]

null_comparison <- rbindlist(list(comparison, main_comparison), use.names=TRUE, fill=TRUE)
null_comparison <- null_comparison[, .(sigma, model, island, empirical, empirical_se,
                                       null_mean, null_sd, null_se, n_null_networks,
                                       z_score, difference, se_difference,
                                       ci_lower, ci_upper, differs)]
setorder(null_comparison, sigma, model, island)

fwrite(null_comparison, file.path(dir_out, "sensitivity_damage_null_comparison.csv"))

message("Saved: sensitivity_damage_extinction_curves.csv, sensitivity_damage_persistence.csv ",
        "and sensitivity_damage_null_comparison.csv")
