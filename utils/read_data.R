library(xts)
library(mev)
source("utils/new_extgp.R") # For EGPDs fit with possible negative xi values

read_data_PR <- function(name_file, idx_season, idx_city, Q_ref, prob_q,
                         seq_years_calibration, seq_years_validation, do_prepro) {
  load(name_file)
  X <- xts::as.xts(pr.xts[idx_season][[1]][, idx_city])
  
  if (anyNA(X)) X <- X[!is.na(X)]
  
  # Precipitations under 0.6mm set to 0
  X[X <= 0.6] <- 0.0
  calib_m <- X[seq_years_calibration]
  valid_m <- X[seq_years_validation]
  
  if (do_prepro) {
    Q_m_calib <- as.numeric(quantile(calib_m, prob = prob_q, na.rm = TRUE))
    Q_m_valid <- as.numeric(quantile(valid_m, prob = prob_q, na.rm = TRUE))
    if (Q_m_calib != 0) calib_m <- calib_m * (Q_ref / Q_m_calib)
    if (Q_m_valid != 0) valid_m <- valid_m * (Q_ref / Q_m_valid)
  }
  return(c(calib_m, valid_m))
}

read_data_PME_PR <- function(name_file, idx_season, idx_city, Q_ref, prob_q,
                             seq_years_calibration, seq_years_validation1,
                             seq_years_validation2, seq_years_validation3,
                             do_prepro) {
  load(name_file)
  X <- xts::as.xts(pr.xts[idx_season][[1]][, idx_city])
  
  if (anyNA(X)) X <- X[!is.na(X)]
  
  X[X <= 0.6] <- 0.0
  calib_m  <- X[seq_years_calibration]
  valid1_m <- X[seq_years_validation1]
  valid2_m <- X[seq_years_validation2]
  valid3_m <- X[seq_years_validation3]
  
  if (do_prepro) {
    Q_m_calib  <- as.numeric(quantile(calib_m, prob = prob_q, na.rm = TRUE))
    Q_m_valid1 <- as.numeric(quantile(valid1_m, prob = prob_q, na.rm = TRUE))
    Q_m_valid2 <- as.numeric(quantile(valid2_m, prob = prob_q, na.rm = TRUE))
    Q_m_valid3 <- as.numeric(quantile(valid3_m, prob = prob_q, na.rm = TRUE))
    
    if (Q_m_calib != 0)  calib_m  <- calib_m * (Q_ref / Q_m_calib)
    if (Q_m_valid1 != 0) valid1_m <- valid1_m * (Q_ref / Q_m_valid1)
    if (Q_m_valid2 != 0) valid2_m <- valid2_m * (Q_ref / Q_m_valid2)
    if (Q_m_valid3 != 0) valid3_m <- valid3_m * (Q_ref / Q_m_valid3)
  }
  return(c(calib_m, valid1_m, valid2_m, valid3_m))
}

bootstrap_egpd_se <- function(exc_data, thr_val, B = 1000) {
  n <- length(exc_data)
  boot_matrix <- matrix(NA, nrow = B, ncol = 3)
  
  for (b in 1:B) {
    sample_b <- sample(exc_data, size = n, replace = TRUE)
    
    try({
      fit_gpd_b <- mev::fit.gpd(xdat = sample_b, thresh = 0)
      scale_init_b <- max(as.numeric(fit_gpd_b$estimate[1]), 1e-3)
      shape_init_b <- min(as.numeric(fit_gpd_b$estimate[2]), 0.99)
      
      fit_egpd_b <- new_fit_extgp(data = sample_b, model = 1, init = c(1, scale_init_b, shape_init_b),
                                  method = "mle", censoring = c(0, Inf), rounded = 0, plots=FALSE)
      
      boot_matrix[b, ] <- fit_egpd_b$fit$mle
    }, silent = TRUE)
  }
  
  se_kappa <- sd(boot_matrix[, 1], na.rm = TRUE)
  se_sigma <- sd(boot_matrix[, 2], na.rm = TRUE)
  se_xi    <- sd(boot_matrix[, 3], na.rm = TRUE)
  
  return(c(se_kappa, se_sigma, se_xi))
}

define_list_parameters_boot <- function(N, exc_ref, list_models, thr_ref, prob, B = 0) {
  
  list_parameters <- matrix(0, nrow = N + 1, ncol = 6)
  list_se         <- matrix(0, nrow = N + 1, ncol = 6)
  
  # Reference fit
  fit_gpd <- mev::fit.gpd(xdat = exc_ref, thresh = 0)
  scale_init <- max(as.numeric(fit_gpd$estimate[1]), 1e-3)
  shape_init <- min(as.numeric(fit_gpd$estimate[2]), 0.99)
  
  fit_egpd <- new_fit_extgp(data = exc_ref, model = 1, init = c(1, scale_init, shape_init),
                            method = "mle", censoring = c(0, Inf), rounded = 0, plots=FALSE)
  
  params_ref <- fit_egpd$fit$mle
  list_parameters[1, ] <- c(1, 0, params_ref[1], 0, params_ref[2], params_ref[3])
  
  if (B > 0) {
    se_ref <- bootstrap_egpd_se(exc_ref, thr_ref, B = B)
    list_se[1, ] <- c(0, 0, se_ref[1], 0, se_ref[2], se_ref[3])
  }
  
  # Model fits
  for (i in 1:N) {
    mod <- list_models[[i]]
    thr_mod <- as.numeric(quantile(mod, prob = prob, na.rm = TRUE))
    exc_mod <- mod[mod > thr_mod] - thr_mod
    
    fit_gpd <- mev::fit.gpd(xdat = exc_mod, thresh = 0)
    scale_init <- max(as.numeric(fit_gpd$estimate[1]), 1e-3)
    shape_init <- min(as.numeric(fit_gpd$estimate[2]), 0.99)
    
    fit_egpd <- new_fit_extgp(data = exc_mod, model = 1, init = c(1, scale_init, shape_init),
                              method = "mle", censoring = c(0, Inf), rounded = 0, plots=FALSE)
    
    params_mod <- fit_egpd$fit$mle
    list_parameters[(i + 1), ] <- c(1, 0, params_mod[1], 0, params_mod[2], params_mod[3])
    
    if (B > 0) {
      se_mod <- bootstrap_egpd_se(exc_mod, thr_mod, B = B)
      list_se[(i + 1), ] <- c(0, 0, se_mod[1], 0, se_mod[2], se_mod[3])
    }
  }
  
  colnames(list_parameters) <- c("type", "p", "kappa", "delta", "sigma", "xi")
  colnames(list_se)         <- c("type", "p", "kappa", "delta", "sigma", "xi")
  
  if (B > 0) {
    return(list(estimates = list_parameters, se = list_se))
  } else {
    return(list_parameters)
  }
}

# Wrapper for non-bootstrapped call
define_list_parameters <- function(N, exc_ref, list_models, thr_ref, prob) {
  define_list_parameters_boot(N, exc_ref, list_models, thr_ref, prob, B = 0)
}