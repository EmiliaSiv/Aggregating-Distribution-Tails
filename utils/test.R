source("utils/likelihood.R")
Rcpp::sourceCpp("utils/crps.cpp")

all_tests <- function(excref, paramshat, list_estimates,
                      list_beta = c(1e-6, 0.5, 1), ngrid = 10001) {
  
  p_value <- uniformity_test(excref, paramshat, list_estimates)
  distance_value <- log_score(excref, paramshat, list_estimates)
  
  # Evaluate CRPS across all beta values using a single Fgrid calculation
  crps_values <- crps_score_multi(excref, paramshat, list_estimates, list_beta, ngrid)
  
  res <- c(p_value, distance_value, crps_values)
  names(res) <- c("p_value", "log_score", paste0("crps_beta_", list_beta))
  return(res)
}

crps_score_multi <- function(exc_ref, params_hat, estimates_hat, list_beta, ngrid = 10001) {
  min_val <- min(exc_ref)
  max_val <- max(exc_ref)
  
  # Safe grid boundary calculations
  min_grid <- if (min_val <= 0) min_val * 2 else 0
  max_grid <- if (max_val >= 0) (max_val + 1) * 5 else max_val / 2
  
  grid  <- seq(min_grid, max_grid, length.out = ngrid)
  Fgrid <- paggr(grid, alpha = params_hat[1], w = params_hat[-1],
                 estimates = estimates_hat)
  
  # Vectorized CRPS over all beta parameters
  crps_res <- vapply(list_beta, function(beta) {
    crps_val <- crps_alpha(grid, Fgrid, beta, exc_ref)
    round(crps_val, 3)
  }, numeric(1))
  
  return(crps_res)
}

crps_score <- function(exc_ref, params_hat, estimates_hat, beta, ngrid = 10001) {
  crps_score_multi(exc_ref, params_hat, estimates_hat, beta, ngrid)
}

log_score <- function(exc_ref, params_hat, estimates_hat) {
  f_aggr <- daggr(exc_ref, alpha = params_hat[1], w = params_hat[-1],
                  estimates = estimates_hat)
  
  # Safe log transform to prevent -Inf
  f_aggr_safe <- pmax(f_aggr, .Machine$double.xmin)
  log_scores  <- log(f_aggr_safe)
  
  return(round(mean(log_scores), 3))
}

uniformity_test <- function(exc_ref, params_hat, estimates_hat) {
  U <- paggr(exc_ref, alpha = params_hat[1], w = params_hat[-1],
             estimates = estimates_hat)
  
  p_value <- ks.test(U, "punif", min = 0, max = 1)$p.value
  return(round(p_value, 3))
}