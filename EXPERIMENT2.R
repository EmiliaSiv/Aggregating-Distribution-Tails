library(future.apply)
library(goftest)

# Load utils functions
source("utils/read_data.R")
source("utils/calibration.R")
source("utils/test.R")

# Cities and seasons to iterate over
list_cities <- c("Paris", "London", "Rome", "Madrid", "Berlin", "Stockholm", "Istanbul")
list_season <- c("winter", "spring", "summer", "fall")
model_names <- c("CNRM-CM6-1", "GFDL-CM4", "IPSL-CM6A-LR", "MRI-ESM2-0", "UKESM1-0-LL")
model_files <- c(
  "datasets/CNRM-CM6-1_all.Rdata",
  "datasets/GFDL-CM4_all.Rdata",
  "datasets/IPSL-CM6A-LR_all.Rdata",
  "datasets/MRI-ESM2-0_all.Rdata",
  "datasets/UKESM1-0-LL_all.Rdata"
)

# Split 1981-2100 into one calibration and three validation periods, each of 30 years
starting_year_calib <- 1981
ending_year_calib <- 2010
starting_year_valid1 <- 2011
ending_year_valid1 <- 2040
starting_year_valid2 <- 2041
ending_year_valid2 <- 2070
starting_year_valid3 <- 2071
ending_year_valid3 <- 2100
seq_years_calibration <- as.character(seq(starting_year_calib, ending_year_calib, by=1))
seq_years_validation1 <- as.character(seq(starting_year_valid1, ending_year_valid1, by=1))
seq_years_validation2 <- as.character(seq(starting_year_valid2, ending_year_valid2, by=1))
seq_years_validation3 <- as.character(seq(starting_year_valid3, ending_year_valid3, by=1))

N          <- 5  # Number of climate models
nb_methods <- 4  # Number of pooling methods
nb_period  <- 4  # Number of evaluation periods (1 calibration, 3 validation)

# Set parameters for interval scores (betas) and numerical evaluation grid size
betas <- c(1e-6, 0.5, 1)
ngrid <- 10001

# Build a task grid with numeric indices for each city-season combination
grid <- expand.grid(
  idx_city   = seq_along(list_cities),
  idx_season = seq_along(list_season),
  ref_mod    = seq_len(N)
)

# Pre-load all 5 climate models into separate environments
envs_models <- lapply(model_files, function(f) {
  e <- new.env(parent = emptyenv())
  load(f, envir = e)
  return(e)
})

# Worker function to fit pooling methods and run verification tests
run_one <- function(idx_city, idx_season, ref_mod, list_cities, list_season,
                    model_names, envs_models, N, nb_methods, nb_period,
                    seq_years_calibration, seq_years_validation1, seq_years_validation2,
                    seq_years_validation3, betas, ngrid) {
  
  source("utils/read_data.R")
  source("utils/calibration.R")
  source("utils/test.R")
  library(goftest)
  
  #########################
  ### STEP 1: READ DATA ###
  #########################
  
  city   <- list_cities[idx_city]
  season <- list_season[idx_season]
  ref_str <- model_names[ref_mod]
  
  # Set exceedance threshold probability (higher for some cases)
  prob <- 0.8
  # spring
  if (idx_city == 3 & idx_season == 2) prob <- 0.85
  # summer
  if (idx_city == 1 & idx_season == 3) prob <- 0.85
  if (idx_city == 2 & idx_season == 3) prob <- 0.85
  if (idx_city == 3 & idx_season == 3) prob <- 0.95
  if (idx_city == 4 & idx_season == 3) prob <- 0.95
  if (idx_city == 6 & idx_season == 3) prob <- 0.85
  if (idx_city == 7 & idx_season == 3) prob <- 0.97
  # fall
  if (idx_city == 3 & idx_season == 4) prob <- 0.85
  if (idx_city == 4 & idx_season == 4) prob <- 0.85
  
  prob_q <- 0.9 # Reference quantile probability for preprocessing
  
  # Extract Reference Model Data from preloaded environment
  X_ref <- xts::as.xts(envs_models[[ref_mod]]$pr.xts[idx_season][[1]][, idx_city])
  X_ref <- X_ref[!is.na(X_ref)]
  
  # Precipitations under 0.6mm are 0
  X_ref[X_ref <= 0.6] <- 0.0
  
  calib_ref  <- X_ref[seq_years_calibration]
  valid_ref1 <- X_ref[seq_years_validation1]
  valid_ref2 <- X_ref[seq_years_validation2]
  valid_ref3 <- X_ref[seq_years_validation3]
  
  Q_ref     <- as.numeric(quantile(calib_ref, prob = prob_q))
  do_prepro <- (Q_ref != 0)
  
  # Load and preprocess the other (N - 1) ensemble models
  model_files <- c(
    "datasets/CNRM-CM6-1_all.Rdata",
    "datasets/GFDL-CM4_all.Rdata",
    "datasets/IPSL-CM6A-LR_all.Rdata",
    "datasets/MRI-ESM2-0_all.Rdata",
    "datasets/UKESM1-0-LL_all.Rdata"
  )
  
  other_mods <- setdiff(seq_len(N), ref_mod)
  models_raw <- lapply(other_mods, function(mod) {
    read_data_PME_PR(model_files[mod], idx_season, idx_city,
                     Q_ref, prob_q, seq_years_calibration, seq_years_validation1,
                     seq_years_validation2, seq_years_validation3, do_prepro)
  })
  
  calibration_data <- lapply(models_raw, function(d) d[seq_years_calibration])
  validation_data1 <- lapply(models_raw, function(d) d[seq_years_validation1])
  validation_data2 <- lapply(models_raw, function(d) d[seq_years_validation2])
  validation_data3 <- lapply(models_raw, function(d) d[seq_years_validation3])
  
  # Compute thresholds and exceedances on Reference Data
  u_c <- as.numeric(quantile(calib_ref, prob = prob))
  excref_calib <- calib_ref[calib_ref > u_c] - u_c
  if (any(excref_calib == 0)) warning(sprintf("Zeros in calib: %s - %s - Model %d", city, season, ref_mod))
  
  u_v1 <- as.numeric(quantile(valid_ref1, prob = prob))
  excref_valid1 <- valid_ref1[valid_ref1 > u_v1] - u_v1
  if (any(excref_valid1 == 0)) warning(sprintf("Zeros in valid1: %s - %s - Model %d", city, season, ref_mod))
  
  u_v2 <- as.numeric(quantile(valid_ref2, prob = prob))
  excref_valid2 <- valid_ref2[valid_ref2 > u_v2] - u_v2
  if (any(excref_valid2 == 0)) warning(sprintf("Zeros in valid2: %s - %s - Model %d", city, season, ref_mod))
  
  u_v3 <- as.numeric(quantile(valid_ref3, prob = prob))
  excref_valid3 <- valid_ref3[valid_ref3 > u_v3] - u_v3
  if (any(excref_valid3 == 0)) warning(sprintf("Zeros in valid3: %s - %s - Model %d", city, season, ref_mod))
  
  ### EGPDs Estimations ###
  list_parameters_calib  <- define_list_parameters((N - 1), excref_calib,  calibration_data, u_c,  prob)
  list_parameters_valid1 <- define_list_parameters((N - 1), excref_valid1, validation_data1, u_v1, prob)
  list_parameters_valid2 <- define_list_parameters((N - 1), excref_valid2, validation_data2, u_v2, prob)
  list_parameters_valid3 <- define_list_parameters((N - 1), excref_valid3, validation_data3, u_v3, prob)
  
  list_estimates <- list(list_parameters_calib, list_parameters_valid1,
                         list_parameters_valid2, list_parameters_valid3)
  
  list_estimates_calibration <- list_parameters_calib[-1, ]
  list_estimates_validation1 <- list_parameters_valid1[-1, ]
  list_estimates_validation2 <- list_parameters_valid2[-1, ]
  list_estimates_validation3 <- list_parameters_valid3[-1, ]
  
  ####################################
  ### STEP 2: POOLING OPTIMIZATION ###
  ####################################
  
  # linear, log linear, alpha, averages
  results_all_pooling <- all_pooling_methods((N - 1), nb_methods,
                                             excref_calib,
                                             list_estimates_calibration)
  
  # Extract parameters and objective values
  all_params_methods <- results_all_pooling[, -(N + 1)]
  list_values_fit    <- results_all_pooling[, (N + 1)]
  
  ##################################
  ### STEP 3: VERIFICATION TOOLS ###
  ##################################
  
  # Period 1 = calibration, 2-4 = validation sets
  excref_list    <- list(excref_calib, excref_valid1, excref_valid2, excref_valid3)
  estimates_list <- list(list_estimates_calibration, list_estimates_validation1,
                         list_estimates_validation2, list_estimates_validation3)
  
  list_p_values_KS <- matrix(0, nb_methods, nb_period)
  list_distances   <- matrix(0, nb_methods, nb_period)
  list_IS_beta1    <- matrix(0, nb_methods, nb_period)
  list_IS_beta2    <- matrix(0, nb_methods, nb_period)
  list_IS_beta3    <- matrix(0, nb_methods, nb_period)
  
  # Evaluate each pooling method across all periods
  for (idx in seq_len(nb_methods)) {
    paramshat <- all_params_methods[idx, ]
    
    for (p in seq_len(nb_period)) {
      tests <- all_tests(excref_list[[p]], paramshat, estimates_list[[p]],
                         betas, ngrid)
      list_p_values_KS[idx, p] <-  tests[1]
      list_distances[idx, p]   <- -tests[2]
      list_IS_beta1[idx, p]    <- -tests[3]
      list_IS_beta2[idx, p]    <- -tests[4]
      list_IS_beta3[idx, p]    <- -tests[5]
    }
  }
  
  message(sprintf("Processed: %s - %s | Ref: Model %d (%s)", city, season, ref_mod, ref_str))
  
  # Return all computed results
  return(list(
    city               = city,
    season             = season,
    ref_mod            = ref_mod,
    ref_name           = ref_str,
    list_estimates     = list_estimates,
    all_params_methods = all_params_methods,
    list_values_fit    = list_values_fit,
    p_values_KS        = list_p_values_KS,
    distances          = list_distances,
    IS_beta1           = list_IS_beta1,
    IS_beta2           = list_IS_beta2,
    IS_beta3           = list_IS_beta3
  ))
}

# Configure parallel execution using available CPU cores (leaving one core free)
plan(multisession, workers = max(1, min(nrow(grid), parallel::detectCores() - 1)))

# Run tests in parallel across all city-season pairs
results_all <- future_Map(
  run_one,
  idx_city   = grid$idx_city,
  idx_season = grid$idx_season,
  ref_mod    = grid$ref_mod,
  MoreArgs   = list(
    list_cities           = list_cities,
    list_season           = list_season,
    model_names           = model_names,
    envs_models           = envs_models,
    N                     = N,
    nb_methods            = nb_methods,
    nb_period             = nb_period,
    seq_years_calibration = seq_years_calibration,
    seq_years_validation1 = seq_years_validation1,
    seq_years_validation2 = seq_years_validation2,
    seq_years_validation3 = seq_years_validation3,
    betas                 = betas,
    ngrid                 = ngrid
  ),
  future.seed = 123 # For reproducibility
)

# Reset parallel backend to sequential execution
plan(sequential)

# Name each element of the output list ("City_season_Model")
names(results_all) <- paste0(
  list_cities[grid$idx_city], "_",
  list_season[grid$idx_season], "_Model",
  grid$ref_mod
)

#####################
### PRINT RESULTS ###
#####################

method_names <- c("Linear", "Log-Linear", "Alpha", "Averages")
period_names <- c("VALIDATION 1 (2011-2040)",
                  "VALIDATION 2 (2041-2070)",
                  "VALIDATION 3 (2071-2100)")

summarize_subset <- function(sub_results) {
  if (length(sub_results) == 0) return(NULL)
  
  rows <- list()
  
  valid_labels <- c("VALIDATION 1 (2011-2040)",
                    "VALIDATION 2 (2041-2070)",
                    "VALIDATION 3 (2071-2100)")
  
  for (v_idx in seq_along(valid_labels)) {
    p <- v_idx + 1 # Period 1 is calibration; 2, 3, 4 are V1, V2, V3
    
    # Extract matrices (rows = methods, cols = city/ref_mod runs)
    pval_mat <- sapply(sub_results, function(r) r$p_values_KS[, p])
    logs_mat <- sapply(sub_results, function(r) r$distances[, p])
    isb1_mat <- sapply(sub_results, function(r) r$IS_beta1[, p])
    isb2_mat <- sapply(sub_results, function(r) r$IS_beta2[, p])
    isb3_mat <- sapply(sub_results, function(r) r$IS_beta3[, p])
    
    if (is.null(dim(pval_mat))) {
      pval_mat <- matrix(pval_mat, nrow = nb_methods)
      logs_mat <- matrix(logs_mat, nrow = nb_methods)
      isb1_mat <- matrix(isb1_mat, nrow = nb_methods)
      isb2_mat <- matrix(isb2_mat, nrow = nb_methods)
      isb3_mat <- matrix(isb3_mat, nrow = nb_methods)
    }
    
    rows[[v_idx]] <- data.frame(
      Period      = valid_labels[v_idx],
      Method      = method_names,
      Calib_pct   = round(rowMeans(pval_mat > 0.05, na.rm = TRUE) * 100, 1),
      Mean_LogS   = round(rowMeans(logs_mat, na.rm = TRUE), 4),
      Mean_IS_b1  = round(rowMeans(isb1_mat, na.rm = TRUE), 4),
      Mean_IS_b2 = round(rowMeans(isb2_mat, na.rm = TRUE), 4),
      Mean_IS_b3  = round(rowMeans(isb3_mat, na.rm = TRUE), 4)
    )
  }
  
  do.call(rbind, rows)
}

cat("\n--------------------------------------------------------\n")
cat("SUMMARY BY SEASON (AVERAGED ACROSS CITIES & REFERENCE MODELS)\n")
cat("--------------------------------------------------------\n")

for (s in c("winter", "spring", "summer", "fall")) {
  season_res <- Filter(function(r) r$season == s, results_all)
  
  if (length(season_res) > 0) {
    cat(sprintf("\n--- SEASON: %s (n = %d runs) ---\n", toupper(s), length(season_res)))
    print(summarize_subset(season_res), row.names = FALSE)
  }
}

cat("\n----------------------------------------------------------------\n")
cat("GENERAL SUMMARY ACROSS ALL SEASONS, CITIES & REFERENCE MODELS\n")
cat("----------------------------------------------------------------\n\n")

general_summary <- summarize_subset(results_all)
print(general_summary, row.names = FALSE)
