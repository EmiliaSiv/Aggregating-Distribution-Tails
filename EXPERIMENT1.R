library(future.apply)
library(goftest)
library(ggplot2)

# Load utils functions
source("utils/read_data.R")
source("utils/calibration.R")
source("utils/test.R")
source("utils/plot.R")

# Cities and seasons to iterate over
list_cities <- c("Paris", "London", "Rome", "Madrid", "Berlin", "Stockholm", "Istanbul")
list_season <- c("winter", "spring", "summer", "fall")

# Split 1981-2020 into alternating odd (calibration) and even (validation) years
starting_year <- 1981
ending_year   <- 2020
seq_years_calibration <- as.character(seq(starting_year, ending_year, by = 2))
seq_years_validation  <- as.character(seq(starting_year + 1, ending_year, by = 2))

N          <- 5    # Number of climate models
nb_methods <- 4    # Number of pooling methods
nb_period  <- 2    # Number of evaluation periods (1 = calibration, 2 = validation)
B          <- 100  # Number of bootstrap iterations (for standard error in EGPDs' fit)

# Set parameters for interval scores (betas) and numerical evaluation grid size
betas <- c(1e-6, 0.5, 1)
ngrid <- 10001

# Plot settings
colors_plot <- c("royalblue", "darkorange", "forestgreen", "purple", "gold", "black", "red")
types_plot  <- c(1, 1, 1, 1, 1, 1, 1)
thick_plot  <- c(2, 2, 2, 2, 2, 2.5, 3)

# Build a task grid with numeric indices for each city-season combination
grid <- expand.grid(
  idx_city   = seq_along(list_cities),
  idx_season = seq_along(list_season)
)

# Load ERA5
env_era5 <- new.env(parent = emptyenv())
load("datasets/era5-all.Rdata", envir = env_era5)

# Worker function to fit pooling methods and run verification tests
run_one <- function(idx_city, idx_season, list_cities, list_season, env_era5,
                    N, nb_methods, nb_period, seq_years_calibration,
                    seq_years_validation, B, betas, ngrid, colors_plot,
                    types_plot, thick_plot) {
  
  source("utils/read_data.R")
  source("utils/calibration.R")
  source("utils/test.R")
  source("utils/plot.R")
  library(goftest)
  library(ggplot2)
  
  #########################
  ### STEP 1: READ DATA ###
  #########################
  
  city   <- list_cities[idx_city]
  season <- list_season[idx_season]
  
  # Plot settings
  season_out   <- if (season == "fall") "Autumn" else season
  season_title <- paste0(toupper(substring(season_out, 1, 1)), substring(season_out, 2))
  fig_dir  <- paste0("figures/")
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  file_suffix <- paste0("_", city, "-", season_out, ".pdf")
  title_qq_calib <- paste0("Calibration\n ", city, ", ", season_title)
  title_qq_valid <- paste0("Validation\n ", city, ", ", season_title)
  title_alpha    <- paste0("CDF above threshold\n ", city, ", ", season_title)
  title_ratio    <- paste0("CDF ratio relative to reference\n ", city, ", ", season_title)
  
  # Set exceedance threshold probability (higher for drier summer climates)
  prob <- 0.8
  if (idx_city == 2 && idx_season == 3) prob <- 0.85 # London, summer
  if (idx_city == 4 && idx_season == 3) prob <- 0.90 # Madrid, summer
  if (idx_city == 3 && idx_season == 3) prob <- 0.92 # Rome, summer
  if (idx_city == 7 && idx_season == 3) prob <- 0.95 # Istanbul, summer
  
  prob_q <- 0.9 # Reference quantile probability for preprocessing
  
  # Extract ERA5 reference precipitation data and remove missing values
  X_era5 <- xts::as.xts(env_era5$pr.xts[idx_season][[1]][, idx_city])
  X_era5 <- X_era5[!is.na(X_era5)]
  
  # Treat precipitations under 0.6mm as dry days (0.0 mm)
  X_era5[X_era5 <= 0.6] <- 0.0
  
  # Split reference data into calibration and validation sets and compute Q_ref
  calib_ref <- X_era5[seq_years_calibration]
  valid_ref <- X_era5[seq_years_validation]
  Q_ref     <- as.numeric(quantile(calib_ref, prob = prob_q))
  do_prepro <- (Q_ref != 0)
  
  # Load, preprocess, and split data for each of the 5 climate models
  model_files <- c(
    "datasets/CNRM-CM6-1_all.Rdata",
    "datasets/GFDL-CM4_all.Rdata",
    "datasets/IPSL-CM6A-LR_all.Rdata",
    "datasets/MRI-ESM2-0_all.Rdata",
    "datasets/UKESM1-0-LL_all.Rdata"
  )
  
  models_raw <- lapply(model_files, function(f) {
    read_data_PR(f, idx_season, idx_city, Q_ref, prob_q,
                 seq_years_calibration, seq_years_validation, do_prepro)
  })
  
  calibration_data <- lapply(models_raw, function(d) d[seq_years_calibration])
  validation_data  <- lapply(models_raw, function(d) d[seq_years_validation])
  
  models_calib <- setNames(lapply(calibration_data, as.numeric), paste0("M", seq_len(N)))
  models_valid <- setNames(lapply(validation_data,  as.numeric), paste0("M", seq_len(N)))
  
  # QQ plot
  xlim_qq <- range(c(calib_ref, valid_ref), na.rm = TRUE)
  ylim_qq <- range(c(unlist(models_calib), unlist(models_valid)), na.rm = TRUE)
  plot_qqplots(as.numeric(calib_ref), models_calib,
               paste0(fig_dir, "QQplot_Calibration", file_suffix),
               title_qq_calib, colors_plot, xlim_qq, ylim_qq)
  plot_qqplots(as.numeric(valid_ref), models_valid,
               paste0(fig_dir, "QQplot_Validation", file_suffix),
               title_qq_valid, colors_plot, xlim_qq, ylim_qq)
  
  # Compute thresholds (u_c, u_v) and positive exceedances on reference data
  u_c <- as.numeric(quantile(calib_ref, prob = prob))
  excref_calib <- calib_ref[calib_ref > u_c] - u_c
  if (any(excref_calib == 0)) warning(sprintf("Zeros in Calibration: %s - %s", city, season))
  
  u_v <- as.numeric(quantile(valid_ref, prob = prob))
  excref_valid <- valid_ref[valid_ref > u_v] - u_v
  if (any(excref_valid == 0)) warning(sprintf("Zeros in Validation: %s - %s", city, season))
  
  ### EGPDs Estimations ###
  res_calib <- define_list_parameters_boot(N, excref_calib, calibration_data, u_c, prob, B = B)
  res_valid <- define_list_parameters_boot(N, excref_valid, validation_data, u_v, prob, B = B)
  
  list_parameters_calib <- res_calib$estimates
  se_parameters_calib   <- res_calib$se
  list_parameters_valid <- res_valid$estimates
  se_parameters_valid   <- res_valid$se
  
  # Isolate climate model estimates (excluding row 1, which is the reference)
  list_estimates_calibration <- list_parameters_calib[-1, ]
  list_estimates_validation  <- list_parameters_valid[-1, ]
  
  list_estimates <- list(list_parameters_calib, list_parameters_valid)
  list_se        <- list(se_parameters_calib, se_parameters_valid)
  
  ####################################
  ### STEP 2: POOLING OPTIMIZATION ###
  ####################################
  
  # linear, log linear, alpha, averages
  results_all_pooling <- all_pooling_methods(N, nb_methods,
                                             excref_calib,
                                             list_estimates_calibration)
  
  # Extract parameters and objective values
  all_params_methods <- results_all_pooling[, -(N + 2)]
  list_values_fit    <- results_all_pooling[, (N + 2)]
  
  # Plots
  exc_list <- lapply(1:N, function(i) {
    mod <- validation_data[[i]]
    thr_mod <- as.numeric(quantile(mod, prob = prob))
    as.numeric(mod[mod > thr_mod] - thr_mod)
  })
  all_exc_valid_list <- c(exc_list, list(as.numeric(excref_valid)))
  # Alpha-pooling
  idx <- 3
  paramshat <- all_params_methods[idx, ]
  y <- as.numeric(excref_valid)
  y <- c(y, range(10, 40))
  estimates <- list_estimates_validation
  Faggr_valid <- paggr(sort(y), alpha = paramshat[1], w = paramshat[-1],
                       estimates = estimates)
  y_sorted <- sort(as.numeric(y))
  x_aggr <- y_sorted + u_v
  y_aggr <- prob + (1 - prob) * as.numeric(Faggr_valid)
  x_lim_total <- c(0, 40)
  ticks_at    <- pretty(x_lim_total)
  
  # Plot CDF above threshold
  pdf(file = paste0(fig_dir, "Alpha_validation", file_suffix), width = 7, height = 5)
  par(mar = c(5.1, 6.0, 4.5, 2.1))
  plot_cond_ecdf(excref_valid, u_ref = u_v, prob = prob, col = colors_plot[(N + 1)],
                 lwd = thick_plot[(N + 1)], lty = types_plot[(N + 1)], xlim = x_lim_total,
                 main = title_alpha, xlab = "Precipitation (in mm)", ylab = "CDF",
                 cex.lab = 1.7, cex.axis = 1.7, cex.main = 1.8, xaxt = "n")
  axis(side = 1, at = ticks_at, labels = ticks_at, cex.axis = 1.7)
  for (i in 1:N) plot_cond_ecdf(all_exc_valid_list[[i]], u_ref = u_v, prob = prob,
                                col = colors_plot[i], lwd = thick_plot[i],
                                lty = types_plot[i], add = TRUE)
  abline(v = u_v, lty = 2, mgp = c(3, 3, 0))
  abline(h = prob, lty = 2)
  mtext(text = "threshold u", side = 1, at = u_v, line = 2)
  mtext(text = expression(p[u]), side = 2, at = prob, line = 2.5, las = 1)
  lines(x = x_aggr, y = y_aggr, col = colors_plot[(N + 2)], lwd = thick_plot[(N + 2)],
        lty = types_plot[(N + 2)])
  dev.off()
  
  # Plot CDF ratio relative to reference
  pdf(file = paste0(fig_dir, "Alpha_validation_ratio", file_suffix), width = 7, height = 5)
  par(mar = c(5.1, 6.0, 4.5, 2.1))
  x_lim_exc  <- range(unlist(all_exc_valid_list), na.rm = TRUE)
  x_grid_exc <- seq(x_lim_exc[1], x_lim_exc[2], length.out = 2000)
  f_exc_ref <- ecdf(as.numeric(excref_valid))
  diff_exc_cdf <- lapply(1:N, function(i) {
    ecdf(all_exc_valid_list[[i]])(x_grid_exc) / f_exc_ref(x_grid_exc)
  })
  seq_clean <- seq(-1, -10)
  Faggr_valid_bis <- paggr(x_grid_exc, alpha = paramshat[1], w = paramshat[-1],
                           estimates = estimates)
  diff_aggr <- Faggr_valid_bis / f_exc_ref(x_grid_exc)
  plot(x_grid_exc[seq_clean], diff_exc_cdf[[1]][seq_clean], type = "l",
       col = colors_plot[1], lwd = thick_plot[1], lty = types_plot[1],
       xlim = x_lim_total - u_v, ylim = c(0.5, 1.6), main = title_ratio,
       xlab = "Precipitation (in mm)", ylab = "",
       cex.lab = 1.7, cex.axis = 1.7, cex.main = 1.8, xaxt = "n")
  mtext(text = expression(F[model] / F[ref]), cex = 1.7, side = 2, line = 2.2)
  axis(side = 1, at = ticks_at - u_v, labels = ticks_at, cex.axis = 1.7)
  for (i in 2:N) lines(x_grid_exc[seq_clean], diff_exc_cdf[[i]][seq_clean],
                       col = colors_plot[i], lwd = thick_plot[i], lty = types_plot[i])
  lines(x_grid_exc[seq_clean], diff_aggr[seq_clean], col = colors_plot[(N + 2)],
        lwd = thick_plot[(N + 2)], lty = types_plot[(N + 2)])
  abline(h = 1, lty = 2)
  dev.off()
  
  ##################################
  ### STEP 3: VERIFICATION TOOLS ###
  ##################################
  
  # Period 1 = calibration, period 2 = validation
  excref_list    <- list(excref_calib, excref_valid)
  estimates_list <- list(list_estimates_calibration, list_estimates_validation)
  
  # Preallocate matrices (methods x periods) to store test metrics
  list_p_values_KS <- matrix(0, nb_methods, nb_period)
  list_distances   <- matrix(0, nb_methods, nb_period)
  list_IS_beta1    <- matrix(0, nb_methods, nb_period)
  list_IS_beta2    <- matrix(0, nb_methods, nb_period)
  list_IS_beta3    <- matrix(0, nb_methods, nb_period)
  
  # Evaluate each pooling method across both periods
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
  
  message(sprintf("Successfully processed: %s - %s", city, season))
  
  # Return all computed results for this city-season pair
  return(list(
    city               = city,
    season             = season,
    models_calib       = models_calib,
    models_valid       = models_valid,
    list_estimates     = list_estimates,
    list_se            = list_se,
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
  MoreArgs   = list(
    list_cities           = list_cities,
    list_season           = list_season,
    env_era5              = env_era5,
    N                     = N,
    nb_methods            = nb_methods,
    nb_period             = nb_period,
    seq_years_calibration = seq_years_calibration,
    seq_years_validation  = seq_years_validation,
    B                     = B,
    betas                 = betas,
    ngrid                 = ngrid,
    colors_plot           = colors_plot,
    types_plot            = types_plot,
    thick_plot            = thick_plot
  ),
  future.seed = 123 # For reproducibility
)

# Reset parallel backend to sequential execution
plan(sequential)

# Name each element of the output list ("City_season")
names(results_all) <- paste(list_cities[grid$idx_city], list_season[grid$idx_season], sep = "_")

#####################
### PRINT RESULTS ###
#####################

method_names <- c("Linear", "Log-Linear", "Alpha-pooling", "Averages")

for (res in results_all) {
  
  cat("\n--------------------------------\n")
  cat(sprintf("CITY: %s | SEASON: %s\n", res$city, res$season))
  cat("--------------------------------\n")
  
  cat("EGPD PARAMETER ESTIMATES: CALIBRATION\n")
  
  summary_df_egpd_Cal <- data.frame(
    Models   = c("Reference", "Model 1", "Model 2", "Model 3", "Model 4", "Model 5"),
    kappa    = round(res$list_estimates[[1]][, 3], 3),
    se_kappa = round(res$list_se[[1]][, 3], 2),
    sigma    = round(res$list_estimates[[1]][, 5], 3),
    se_sigma = round(res$list_se[[1]][, 5], 2),
    xi       = round(res$list_estimates[[1]][, 6], 3),
    se_xi    = round(res$list_se[[1]][, 6], 2)
  )
  
  print(summary_df_egpd_Cal, row.names = FALSE)
  
  cat("\nEGPD PARAMETER ESTIMATES: VALIDATION\n")
  
  summary_df_egpd_Val <- data.frame(
    Models   = c("Reference", "Model 1", "Model 2", "Model 3", "Model 4", "Model 5"),
    kappa    = round(res$list_estimates[[2]][, 3], 3),
    se_kappa = round(res$list_se[[2]][, 3], 2),
    sigma    = round(res$list_estimates[[2]][, 5], 3),
    se_sigma = round(res$list_se[[2]][, 5], 2),
    xi       = round(res$list_estimates[[2]][, 6], 3),
    se_xi    = round(res$list_se[[2]][, 6], 2)
  )
  
  print(summary_df_egpd_Val, row.names = FALSE)
  
  cat("\nOPTIMAL WEIGHTS\n")
  
  summary_df_weights <- data.frame(
    Methods = method_names[-4],
    alpha   = round(res$all_params_methods[-4, 1], 3),
    w = round(res$all_params_methods[-4, -1], 3)
  )
  
  print(summary_df_weights, row.names = FALSE)
  
  cat("\nSCORES: CALIBRATION\n")
  
  summary_df_Cal <- data.frame(
    Methods = method_names,
    LogS    = round(res$distances[, 1],   3),
    IS_b1   = round(res$IS_beta1[, 1],    3),
    IS_b2   = round(res$IS_beta2[, 1],    3),
    IS_b3   = round(res$IS_beta3[, 1],    3)
  )
  
  print(summary_df_Cal, row.names = FALSE)
  
  cat("\nSCORES: VALIDATION\n")
  
  summary_df_Val <- data.frame(
    Methods = method_names,
    LogS    = round(res$distances[, 2],   3),
    IS_b1   = round(res$IS_beta1[, 2],    3),
    IS_b2   = round(res$IS_beta2[, 2],    3),
    IS_b3   = round(res$IS_beta3[, 2],    3)
  )
  
  print(summary_df_Val, row.names = FALSE)
}

############################
### PLOT ALPHA & WEIGHTS ###
############################

season_levels <- c("Winter", "Spring", "Summer", "Autumn")
weight_names  <- paste0("w", 1:N)
idx           <- 3 # Alpha-pooling

all_seasons_df <- do.call(rbind, lapply(results_all, function(res) {
  season_title <- if (res$season == "fall") "Autumn" else paste0(toupper(substr(res$season, 1, 1)), substring(res$season, 2))
  data.frame(
    City   = factor(res$city, levels = list_cities),
    Season = factor(season_title, levels = season_levels),
    Alpha  = as.numeric(res$all_params_methods[idx, 1])
  )
}))

all_weights_df <- do.call(rbind, lapply(results_all, function(res) {
  season_title <- if (res$season == "fall") "Autumn" else paste0(toupper(substr(res$season, 1, 1)), substring(res$season, 2))
  data.frame(
    City   = factor(res$city, levels = list_cities),
    Season = factor(season_title, levels = season_levels),
    Weight = factor(weight_names, levels = weight_names),
    Value  = as.numeric(res$all_params_methods[idx, -1])
  )
}))

city_separators <- seq(1.5, length(list_cities) - 0.5, by = 1)

# Alpha across seasons

season_colors <- c("Winter" = "cornflowerblue", "Spring" = "chartreuse4",
                   "Summer" = "maroon2", "Autumn" = "chocolate4")
season_shapes <- c("Winter" = 16, "Spring" = 17, "Summer" = 15, "Autumn" = 18)

p_combined <- ggplot(all_seasons_df, aes(x = City, y = Alpha, color = Season, shape = Season)) +
  geom_vline(xintercept = city_separators, color = "gray80", linetype = "dashed", linewidth = 0.6) +
  geom_point(position = position_dodge(width = 0.95), size = 4, alpha = 0.9) +
  scale_color_manual(values = season_colors) +
  scale_shape_manual(values = season_shapes) +
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0.05, 0.15))
  ) +
  labs(
    title = expression(bold(hat(alpha) ~ "parameter across seasons")),
    x = "City",
    y = expression(alpha),
    color = "Season",
    shape = "Season"
  ) +
  theme_minimal(base_size = 15) +
  theme(
    plot.title = element_text(face = "bold", size = 26, hjust = 0.5),
    axis.title.x = element_text(face = "bold", size = 18, margin = margin(t = 10)),
    axis.title.y = element_text(face = "bold", size = 18, margin = margin(r = 10)),
    axis.text.x = element_text(angle = 35, hjust = 1, face = "bold", size = 18),
    axis.text.y = element_text(size = 18, face = "bold"),
    legend.title = element_text(face = "bold", size = 23),
    legend.text = element_text(size = 22),
    legend.position = "right",
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  )

print(p_combined)

ggsave(
  filename = "alpha_all_seasons.png",
  plot = p_combined,
  bg = "white",
  width = 9,
  height = 6,
  dpi = 300
)

# Weights by city and season
dir.create("weights", recursive = TRUE, showWarnings = FALSE)

weight_labels <- parse(text = paste0("w[", 1:N, "]"))
weight_colors <- c("w1" = "royalblue", "w2" = "darkorange", "w3" = "forestgreen", "w4" = "purple", "w5" = "gold")
weight_shapes <- c("w1" = 21, "w2" = 24, "w3" = 22, "w4" = 23, "w5" = 25)

for (s in levels(all_weights_df$Season)) {
  season_df <- subset(all_weights_df, Season == s)
  
  p_season <- ggplot(season_df, aes(x = City, y = Value, color = Weight, fill = Weight, shape = Weight)) +
    geom_vline(xintercept = city_separators, color = "gray80", linetype = "dashed", linewidth = 0.6) +
    geom_point(position = position_dodge(width = 0.95), size = 4, alpha = 0.9) +
    scale_color_manual(
      values = weight_colors,
      breaks = weight_names,
      labels = weight_labels,
      name = "Weights"
    ) +
    scale_fill_manual(
      values = weight_colors,
      breaks = weight_names,
      labels = weight_labels,
      name = "Weights"
    ) +
    scale_shape_manual(
      values = weight_shapes,
      breaks = weight_names,
      labels = weight_labels,
      name = "Weights"
    ) +
    scale_y_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0.05, 0.15))
    ) +
    labs(
      title = paste("Weights values by city\n", s),
      x = "City",
      y = "w"
    ) +
    theme_minimal(base_size = 15) +
    theme(
      plot.title = element_text(face = "bold", size = 26, hjust = 0.5),
      axis.title.x = element_text(face = "bold", size = 18, margin = margin(t = 10)),
      axis.title.y = element_text(face = "bold", size = 18, margin = margin(r = 10)),
      axis.text.x = element_text(angle = 35, hjust = 1, face = "bold", size = 18),
      axis.text.y = element_text(size = 18, face = "bold"),
      legend.title = element_text(face = "bold", size = 23),
      legend.text = element_text(size = 22),
      legend.position = "right",
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  print(p_season)
  
  ggsave(
    filename = paste0("weights/weights_", tolower(s), ".png"),
    plot = p_season,
    bg = "white",
    width = 9,
    height = 6,
    dpi = 300
  )
}