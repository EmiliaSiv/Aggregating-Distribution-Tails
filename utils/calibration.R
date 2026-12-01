source("utils/likelihood.R")

###################
### CALIBRATION ###
###################

### Likelihood function

likelihood_function <- function(ref_exc, estimates, params_init, pooling = "alpha") {
  
  if (pooling == "linear") {
    theta_init <- params_init[-1]
    likegpd_linear <- function(theta_weights, y, estimates) {
      likegpd(c(alpha2theta(1), theta_weights), y, estimates)
    }
    fit <- nlminb(start = theta_init, objective = likegpd_linear,
                  y = ref_exc, estimates = estimates)
    alphahat <- 1
    what <- theta2w(fit$par)
    return(c(alphahat, what, fit$objective))
    
  } else if (pooling == "log linear") {
    theta_init <- params_init[-1]
    likegpd_loglinear <- function(theta_weights, y, estimates) {
      likegpd(c(alpha2theta(1e-6), theta_weights), y, estimates)
    }
    fit <- nlminb(start = theta_init, objective = likegpd_loglinear,
                  y = ref_exc, estimates = estimates)
    alphahat <- 1e-6
    what <- theta2w(fit$par)
    return(c(alphahat, what, fit$objective))
    
  } else if (pooling == "alpha") {
    theta_init <- params_init[-1]
    
    # Computes loglik for a fixed alpha => used to find weights
    likegpd_theta <- function(theta_weights, alpha.fixed, ref_exc, estimates) {
      likegpd(c(alpha2theta(alpha.fixed), theta_weights), ref_exc, estimates)
    }
    
    # Profile loglik along alpha => used to find optimal alpha
    likegpd_alpha <- function(alpha, theta_init, ref_exc, estimates) {
      fit <- nlminb(start = theta_init, objective = likegpd_theta,
                    alpha.fixed = alpha, ref_exc = ref_exc, estimates = estimates)
      likegpd(c(alpha2theta(alpha), fit$par), ref_exc, estimates)
    }
    
    alphahat <- as.numeric(optimize(likegpd_alpha, interval = c(1e-5, 2),
                                    theta_init = theta_init, ref_exc = ref_exc,
                                    estimates = estimates, tol = 1e-3)$minimum)
    
    fit <- nlminb(start = theta_init, objective = likegpd_theta,
                  alpha.fixed = alphahat, ref_exc = ref_exc, estimates = estimates)
    
    what <- theta2w(fit$par)
    return(c(alphahat, what, fit$objective))
  }
}

log_likelihood_score <- function(exc_ref, params_hat, estimates_hat) {
  f_aggr <- daggr(exc_ref, alpha = params_hat[1], w = params_hat[-1],
                  estimates = estimates_hat)
  eps <- 1e-15
  log_lik_scores <- sum(log(pmax(f_aggr, eps)))
  return(log_lik_scores)
}

all_pooling_methods <- function(N, nb_methods, excref_calib, list_estimates_calibration) {
  all_params_methods <- matrix(0, nb_methods, N + 1) # alpha, w1, ..., wN
  list_values_fit     <- matrix(0, nb_methods, 1)
  
  ### 1. LINEAR
  idx <- 1
  params_init <- c(1, rep(0, N - 1))
  results_calib <- likelihood_function(excref_calib, list_estimates_calibration,
                                       params_init, pooling = "linear")
  all_params_methods[idx, ] <- results_calib[-length(results_calib)]
  list_values_fit[idx]      <- results_calib[length(results_calib)]
  
  ### 2. LOG LINEAR
  idx <- 2
  params_init <- c(1e-6, rep(0, N - 1))
  results_calib <- likelihood_function(excref_calib, list_estimates_calibration,
                                       params_init, pooling = "log linear")
  all_params_methods[idx, ] <- results_calib[-length(results_calib)]
  list_values_fit[idx]      <- results_calib[length(results_calib)]
  
  ### 3. ALPHA-POOLING (Multi-start optimization)
  alpha_init <- 0.5
  
  # Helper to convert normalized weights safely to theta
  safe_w2theta <- function(w) {
    w <- pmax(w, 1e-12)
    w <- w / sum(w)
    w2theta(w)
  }
  
  # A. Linear initialization
  w_init_lin <- safe_w2theta(all_params_methods[1, -1])
  results_calib_lin <- likelihood_function(excref_calib, list_estimates_calibration,
                                           c(alpha2theta(alpha_init), w_init_lin), pooling = "alpha")
  fit_lin <- results_calib_lin[length(results_calib_lin)]
  
  # B. Log-linear initialization
  w_init_log <- safe_w2theta(all_params_methods[2, -1])
  results_calib_log <- likelihood_function(excref_calib, list_estimates_calibration,
                                           c(alpha2theta(alpha_init), w_init_log), pooling = "alpha")
  fit_log <- results_calib_log[length(results_calib_log)]
  
  # C. Uniform initialization
  w_init_uni <- safe_w2theta(rep(1 / N, N))
  results_calib_uni <- likelihood_function(excref_calib, list_estimates_calibration,
                                           c(alpha2theta(alpha_init), w_init_uni), pooling = "alpha")
  fit_uni <- results_calib_uni[length(results_calib_uni)]
  
  results_temp <- rbind(results_calib_uni, results_calib_log, results_calib_lin)
  fits_vector  <- c(fit_uni, fit_log, fit_lin)
  
  idx <- 3
  best_idx <- which.min(fits_vector)
  results_best <- results_temp[best_idx, ]
  
  all_params_methods[idx, ] <- results_best[-length(results_best)]
  list_values_fit[idx]      <- results_best[length(results_best)]
  
  ### 4. EQUAL WEIGHTS / SIMPLE AVERAGE
  idx <- 4
  all_params_methods[idx, ] <- c(1, rep(1 / N, N))
  list_values_fit[idx]      <- -log_likelihood_score(excref_calib,
                                                     all_params_methods[idx, ],
                                                     list_estimates_calibration)
  
  return(cbind(all_params_methods, list_values_fit))
}