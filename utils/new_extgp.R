library(mev)

extgp.nll <- getAnywhere("extgp.nll")$objs[[1]]


new_fit_extgp_ml <- function (x, type = 1, prob0 = NA, kappa0 = NA, delta0 = NA, 
                              sigma0 = NA, xi0 = NA, censoring = c(0, Inf), rounded = 0.1, 
                              print = FALSE) 
{
  
  if (type == 0) {
    low_bounds <- c(0.01, -0.7)
    theta0 <- c(sigma0, xi0)
    
    opt <- optim(par = theta0, fn = new_extgp_nll, x = x, censoring = censoring, 
                 rounded = rounded, type = type, 
                 method="Nelder-Mead")
    if (print) {
      print(opt)
    }
    thetahat <- opt$par
    names(thetahat) <- c("sigma", "xi")
  }
  else if (type == 1) {
    low_bounds <- c(0.01, 0.01, -0.7)
    theta0 <- c(kappa0, sigma0, xi0)
    
    opt <- optim(par = theta0, fn = new_extgp_nll, x = x, censoring = censoring, 
                 rounded = rounded, type = type, 
                 method="Nelder-Mead")
    if (print) {
      print(opt)
    }
    thetahat <- opt$par
    names(thetahat) <- c("kappa", "sigma", "xi")
  }
  else if (type == 2) {
    low_bounds <- c(0.01, 0.01, -0.7)
    theta0 <- c(delta0, sigma0, xi0)
    
    opt <- optim(par = theta0, fn = new_extgp_nll, x = x, censoring = censoring, 
                 rounded = rounded, type = type, 
                 method="Nelder-Mead")
    if (print) {
      print(opt)
    }
    thetahat <- opt$par
    names(thetahat) <- c("delta", "sigma", "xi")
  }
  else if (type == 3) {
    low_bounds <- c(0.01, 0.01, 0.01, -0.7)
    theta0 <- c(kappa0, delta0, sigma0, xi0)
    opt <- optim(par = theta0, fn = new_extgp_nll, x = x, censoring = censoring, 
                 rounded = rounded, type = type, 
                 method="Nelder-Mead")
    if (print) {
      print(opt)
    }
    thetahat <- opt$par
    names(thetahat) <- c("kappa", "delta", "sigma", "xi")
   
  }
  else if (type == 4) {
    low_bounds <- c(0.01, 0.01, 0.01, 0.01, -0.7)
    theta0 <- c(prob0, kappa0, delta0, sigma0, xi0)
    opt <- optim(par = theta0, fn = new_extgp_nll, x = x, censoring = censoring, 
                 rounded = rounded, type = type, 
                 method="Nelder-Mead")
    if (print) {
      print(opt)
    }
    thetahat <- opt$par
    names(thetahat) <- c("prob", "kappa", "delta", "sigma", "xi")
    
  }
  return(list(thetahat=thetahat,nll=opt$value))
}



new_extgp_nll <- function (theta, x, censoring, rounded, type) 
{
  x.cens1 <- x[x < censoring[1]]
  x.cens2 <- x[x > censoring[2]]
  x.not.cens <- x[x >= censoring[1] & x <= censoring[2]]
  
  if (theta[length(theta)] < 0) {
    upper_limit <- - theta[(length(theta)-1)]/theta[length(theta)]
    if (max(x) > (censoring[1] + upper_limit)) return(Inf)
  }
  
  if (type == 0) {
    if (theta[1] <= 0 | theta[2] <= -0.7 | theta[2] > 0.99) {
      return(Inf)
    }
    else {
      censor1 <- ifelse(censoring[1] > 0, pextgp(censoring[1], 
                                                 sigma = theta[1], xi = theta[2], type = 0), 
                        0)
      censor2 <- ifelse(censoring[2] < Inf, pextgp(censoring[2], 
                                                   sigma = theta[1], xi = theta[2], type = 0), 
                        1)
      contrib.cens1 <- ifelse(length(x.cens1) > 0, length(x.cens1) * 
                                log(censor1), 0)
      contrib.cens2 <- ifelse(length(x.cens2) > 0, length(x.cens2) * 
                                log(1 - censor2), 0)
      
      contrib.not.cens <- ifelse(rounded == 0, sum(dextgp(x.not.cens, 
                                                          sigma = theta[1], xi = theta[2], type = 0, log = TRUE), na.rm = TRUE),
                                 sum(log(pextgp(x.not.cens + rounded, 
                                                sigma = theta[1], xi = theta[2], type = 0) - 
                                           pextgp(x.not.cens, sigma = theta[1], xi = theta[2], 
                                                  type = 0))))
      
      return(-(contrib.cens1 + contrib.not.cens + contrib.cens2))
    }
  }
  else if (type == 1) {
    if (theta[1] <= 0 | theta[2] <= 0 | theta[3] <= -1.00 | 
        theta[3] > 0.99) {
      return(Inf)
    }
    else {
      censor1 <- ifelse(censoring[1] > 0, pextgp(censoring[1], kappa = theta[1],
                                                 sigma = theta[2], xi = theta[3], 
                                                 type = 1), 0)
      censor2 <- ifelse(censoring[2] < Inf, pextgp(censoring[2], kappa = theta[1],
                                                   sigma = theta[2], xi = theta[3], 
                                                   type = 1), 1)
      contrib.cens1 <- ifelse(length(x.cens1) > 0, length(x.cens1) * 
                                log(censor1), 0)
      contrib.cens2 <- ifelse(length(x.cens2) > 0, length(x.cens2) * 
                                log(1 - censor2), 0)
      
      contrib.not.cens <- ifelse(rounded == 0, sum(dextgp(x.not.cens, 
                                                          kappa = theta[1], sigma = theta[2], xi = theta[3], 
                                                          type = 1, log = TRUE), na.rm = TRUE),
                                 sum(log(pextgp(x.not.cens + rounded,
                                                kappa = theta[1], sigma = theta[2], 
                                                xi = theta[3], type = 1)
                                         - pextgp(x.not.cens, kappa = theta[1],
                                                  sigma = theta[2], xi = theta[3], type = 1))))
      return(-(contrib.cens1 + contrib.not.cens + contrib.cens2))
    }
  }
  else if (type == 2) {
    if (theta[1] <= 0 | theta[1] > 100 | theta[2] <= 0 | 
        theta[3] <= -0.7 | theta[3] > 0.99) {
      return(Inf)
    }
    else {
      censor1 <- ifelse(censoring[1] > 0, pextgp(censoring[1], delta = theta[1],
                                                 sigma = theta[2], xi = theta[3], 
                                                 type = 2), 0)
      censor2 <- ifelse(censoring[2] < Inf, pextgp(censoring[2], delta = theta[1],
                                                   sigma = theta[2], xi = theta[3], 
                                                   type = 2), 1)
      contrib.cens1 <- ifelse(length(x.cens1) > 0, length(x.cens1) * 
                                log(censor1), 0)
      contrib.cens2 <- ifelse(length(x.cens2) > 0, length(x.cens2) * 
                                log(1 - censor2), 0)
      
      
      contrib.not.cens <- ifelse(rounded == 0, sum(dextgp(x.not.cens, 
                                                          delta = theta[1], sigma = theta[2], xi = theta[3], 
                                                          type = 2, log = TRUE), na.rm = TRUE),
                                 sum(log(pextgp(x.not.cens + rounded,
                                                delta = theta[1], sigma = theta[2], 
                                                xi = theta[3], type = 2)
                                         - pextgp(x.not.cens, delta = theta[1],
                                                  sigma = theta[2], xi = theta[3], type = 2))))
      
      return(-(contrib.cens1 + contrib.not.cens + contrib.cens2))
    }
  }
  else if (type == 3) {
    if (theta[1] <= 0 | theta[2] <= 0 | theta[2] > 100 | 
        theta[3] <= 0 | theta[4] <= -0.7 | theta[4] > 0.99) {
      return(Inf)
    }
    else {
      censor1 <- ifelse(censoring[1] > 0, pextgp(censoring[1], 
                                                 kappa = theta[1], delta = theta[2], sigma = theta[3], 
                                                 xi = theta[4], type = 3), 0)
      censor2 <- ifelse(censoring[2] < Inf, pextgp(censoring[2], 
                                                   kappa = theta[1], delta = theta[2], sigma = theta[3], 
                                                   xi = theta[4], type = 3), 1)
      contrib.cens1 <- ifelse(length(x.cens1) > 0, length(x.cens1) * 
                                log(censor1), 0)
      contrib.cens2 <- ifelse(length(x.cens2) > 0, length(x.cens2) * 
                                log(1 - censor2), 0)
      
      contrib.not.cens <- ifelse(rounded == 0, sum(dextgp(x.not.cens, 
                                                          kappa = theta[1], delta = theta[2], sigma = theta[3], 
                                                          xi = theta[4], type = 3, log = TRUE), na.rm = TRUE),
                                 sum(log(pextgp(x.not.cens + rounded, kappa = theta[1], 
                                                delta = theta[2], sigma = theta[3], xi = theta[4], 
                                                type = 3) - pextgp(x.not.cens, kappa = theta[1], 
                                                                   delta = theta[2], sigma = theta[3], xi = theta[4], 
                                                                   type = 3))))
      
      return(-(contrib.cens1 + contrib.not.cens + contrib.cens2))
    }
  }
  else if (type == 4) {
    if (theta[1] < 0 | theta[1] > 1 | theta[2] <= 0 | theta[3] <= 
        0 | theta[4] <= 0 | theta[5] <= -0.7 | theta[5] > 
        0.99 | theta[3] < theta[2]) {
      return(Inf)
    }
    else {
      censor1 <- ifelse(censoring[1] > 0, pextgp(censoring[1], 
                                                 prob = theta[1], kappa = theta[2], delta = theta[3], 
                                                 sigma = theta[4], xi = theta[5], type = 4), 
                        0)
      censor2 <- ifelse(censoring[2] < Inf, pextgp(censoring[2], 
                                                   prob = theta[1], kappa = theta[2], delta = theta[3], 
                                                   sigma = theta[4], xi = theta[5], type = 4), 
                        1)
      contrib.cens1 <- ifelse(length(x.cens1) > 0, length(x.cens1) * 
                                log(censor1), 0)
      contrib.cens2 <- ifelse(length(x.cens2) > 0, length(x.cens2) * 
                                log(1 - censor2), 0)
      
      contrib.not.cens <- ifelse(rounded == 0, sum(dextgp(x.not.cens, 
                                                          prob = theta[1], kappa = theta[2], delta = theta[3], 
                                                          sigma = theta[4], xi = theta[5], type = 4, log = TRUE), na.rm = TRUE),
                                 sum(log(pextgp(x.not.cens + rounded, 
                                                prob = theta[1], kappa = theta[2], delta = theta[3], 
                                                sigma = theta[4], xi = theta[5], type = 4) - 
                                           pextgp(x.not.cens, prob = theta[1], kappa = theta[2], 
                                                  delta = theta[3], sigma = theta[4], xi = theta[5], 
                                                  type = 4))))
      
      return(-(contrib.cens1 + contrib.not.cens + contrib.cens2))
    }
  }
}



new_fit_extgp <- function (data, model = 1, method = c("mle", "pwm"),
                           init, censoring = c(0, Inf), rounded = 0,
                           confint = FALSE, R = 1000, ncpus = 1, 
                           plots = TRUE) 
{
  method <- match.arg(method, c("mle", "pwm"), several.ok = TRUE)
  if ("pwm" %in% method) {
    if (!requireNamespace("gmm", quietly = TRUE)) {
      stop("Package \"gmm\" needed for this function to work. Please install it.", 
           call. = FALSE)
    }
  }
  if (confint) {
    if (!requireNamespace("boot", quietly = TRUE)) {
      stop("Package \"boot\" needed for this function to work. Please install it.", 
           call. = FALSE)
    }
  }
  model <- as.integer(model)[1]
  initsize <- switch(model + 1L, 2, 3, 3, 4, 5)
  if (length(init) != initsize) {
    stop("Invalid starting values in \"init\"; incorrect length.")
  }
  data = data[data > 0]
  if (model == 3 && "pwm" %in% method) {
    stop("No explicit formula for PWMs for this model...")
  }
  x <- seq(0, max(data, na.rm = TRUE), by = 0.05)
  dextgps <- c()
  qextgps <- c()
  if (any(method == "mle")) {
    if (model == 0) {
      res_temp <- new_fit_extgp_ml(x = data, type = 0, sigma0 = init[1], 
                                  xi0 = init[2], censoring = censoring, rounded = rounded)
      fit.mle <- res_temp$thetahat
      if (confint) {
        fit.mle.boot <- boot::boot(data = data, statistic = new_fit_extgp_ml.boot, 
                                   R = R, type = 0, sigma0 = init[1], xi0 = init[2], 
                                   censoring = censoring, rounded = rounded, parallel = "multicore", 
                                   ncpus = ncpus)
        CI.mle.sigma <- boot::boot.ci(boot.out = fit.mle.boot, 
                                      index = 1, type = "perc")$perc[4:5]
        CI.mle.xi <- boot::boot.ci(boot.out = fit.mle.boot, 
                                   index = 2, type = "perc")$perc[4:5]
        CIs.mle <- cbind(CI.mle.sigma, CI.mle.xi)
      }
      dextgp.mle <- dextgp(x = x, type = 1, sigma = fit.mle[1], 
                           xi = fit.mle[2])
      dextgps <- c(dextgps, dextgp.mle)
      if (plots) {
        qextgp.mle <- qextgp(p = c(1:length(data))/(length(data) + 
                                                      1), type = 0, sigma = fit.mle[1], xi = fit.mle[2])
        qextgps <- c(qextgps, qextgp.mle)
        if (confint) {
          q.mle.boot <- mapply(FUN = qextgp, p = list(c(1:length(data))/(length(data) + 
                                                                           1)), type = list(1), sigma = as.list(fit.mle.boot$t[, 
                                                                                                                               1]), xi = as.list(fit.mle.boot$t[, 2]))
          q.mle.L <- apply(q.mle.boot, 1, quantile, 0.025, 
                           na.rm = TRUE)
          q.mle.U <- apply(q.mle.boot, 1, quantile, 0.975, 
                           na.rm = TRUE)
        }
      }
    }
    else if (model == 1) {
      res_temp <- new_fit_extgp_ml(x = data, type = 1, kappa0 = init[1], 
                                  sigma0 = init[2], xi0 = init[3], censoring = censoring, 
                                  rounded = rounded)
      fit.mle <- res_temp$thetahat
      if (confint) {
        fit.mle.boot <- boot::boot(data = data, statistic = new_fit_extgp_ml.boot, 
                                   R = R, type = 1, kappa0 = init[1], sigma0 = init[2], 
                                   xi0 = init[3], censoring = censoring, rounded = rounded, 
                                   parallel = "multicore", ncpus = ncpus)
        CI.mle.kappa <- boot::boot.ci(boot.out = fit.mle.boot, 
                                      index = 1, type = "perc")$perc[4:5]
        CI.mle.sigma <- boot::boot.ci(boot.out = fit.mle.boot, 
                                      index = 2, type = "perc")$perc[4:5]
        CI.mle.xi <- boot::boot.ci(boot.out = fit.mle.boot, 
                                   index = 3, type = "perc")$perc[4:5]
        CIs.mle <- cbind(CI.mle.kappa, CI.mle.sigma, 
                         CI.mle.xi)
      }
      dextgp.mle <- dextgp(x = x, type = 1, kappa = fit.mle[1], 
                           sigma = fit.mle[2], xi = fit.mle[3])
      dextgps <- c(dextgps, dextgp.mle)
      if (plots) {
        qextgp.mle <- qextgp(p = c(1:length(data))/(length(data) + 
                                                      1), type = 1, kappa = fit.mle[1], sigma = fit.mle[2], 
                             xi = fit.mle[3])
        qextgps <- c(qextgps, qextgp.mle)
        if (confint) {
          q.mle.boot <- mapply(FUN = qextgp, p = list(c(1:length(data))/(length(data) + 
                                                                           1)), type = list(1), kappa = as.list(fit.mle.boot$t[, 
                                                                                                                               1]), sigma = as.list(fit.mle.boot$t[, 2]), 
                               xi = as.list(fit.mle.boot$t[, 3]))
          q.mle.L <- apply(q.mle.boot, 1, quantile, 0.025, 
                           na.rm = TRUE)
          q.mle.U <- apply(q.mle.boot, 1, quantile, 0.975, 
                           na.rm = TRUE)
        }
      }
    }
    else if (model == 2) {
      res_temp <- new_fit_extgp_ml(x = data, type = 2, delta0 = init[1], 
                                  sigma0 = init[2], xi0 = init[3], censoring = censoring, 
                                  rounded = rounded)
      fit.mle <- res_temp$thetahat
      if (confint) {
        fit.mle.boot <- boot::boot(data = data, statistic = new_fit_extgp_ml.boot, 
                                   R = R, type = 2, delta0 = init[1], sigma0 = init[2], 
                                   xi0 = init[3], censoring = censoring, rounded = rounded, 
                                   parallel = "multicore", ncpus = ncpus)
        CI.mle.delta <- boot::boot.ci(boot.out = fit.mle.boot, 
                                      index = 1, type = "perc")$perc[4:5]
        CI.mle.sigma <- boot::boot.ci(boot.out = fit.mle.boot, 
                                      index = 2, type = "perc")$perc[4:5]
        CI.mle.xi <- boot::boot.ci(boot.out = fit.mle.boot, 
                                   index = 3, type = "perc")$perc[4:5]
        CIs.mle <- cbind(CI.mle.delta, CI.mle.sigma, 
                         CI.mle.xi)
      }
      dextgp.mle <- dextgp(x = x, type = 2, delta = fit.mle[1], 
                           sigma = fit.mle[2], xi = fit.mle[3])
      dextgps <- c(dextgps, dextgp.mle)
      if (plots) {
        qextgp.mle <- qextgp(p = c(1:length(data))/(length(data) + 
                                                      1), type = 2, delta = fit.mle[1], sigma = fit.mle[2], 
                             xi = fit.mle[3])
        qextgps <- c(qextgps, qextgp.mle)
        if (confint) {
          q.mle.boot <- mapply(FUN = qextgp, p = list(c(1:length(data))/(length(data) + 
                                                                           1)), type = list(2), delta = as.list(fit.mle.boot$t[, 
                                                                                                                               1]), sigma = as.list(fit.mle.boot$t[, 2]), 
                               xi = as.list(fit.mle.boot$t[, 3]))
          q.mle.L <- apply(q.mle.boot, 1, quantile, 0.025, 
                           na.rm = TRUE)
          q.mle.U <- apply(q.mle.boot, 1, quantile, 0.975, 
                           na.rm = TRUE)
        }
      }
    }
    else if (model == 3) {
      res_temp <- new_fit_extgp_ml(x = data, type = 3, kappa0 = init[1], 
                                  delta0 = init[2], sigma0 = init[3], xi0 = init[4], 
                                  censoring = censoring, rounded = rounded)
      fit.mle <- res_temp$thetahat
      if (confint) {
        fit.mle.boot <- boot::boot(data = data, statistic = new_fit_extgp_ml.boot, 
                                   R = R, type = 3, kappa0 = init[1], delta0 = init[2], 
                                   sigma0 = init[3], xi0 = init[4], censoring = censoring, 
                                   rounded = rounded, parallel = "multicore", 
                                   ncpus = ncpus)
        CI.mle.kappa <- boot::boot.ci(boot.out = fit.mle.boot, 
                                      index = 1, type = "perc")$perc[4:5]
        CI.mle.delta <- boot::boot.ci(boot.out = fit.mle.boot, 
                                      index = 2, type = "perc")$perc[4:5]
        CI.mle.sigma <- boot::boot.ci(boot.out = fit.mle.boot, 
                                      index = 3, type = "perc")$perc[4:5]
        CI.mle.xi <- boot::boot.ci(boot.out = fit.mle.boot, 
                                   index = 4, type = "perc")$perc[4:5]
        CIs.mle <- cbind(CI.mle.kappa, CI.mle.delta, 
                         CI.mle.sigma, CI.mle.xi)
      }
      dextgp.mle <- dextgp(x = x, type = 3, kappa = fit.mle[1], 
                           delta = fit.mle[2], sigma = fit.mle[3], xi = fit.mle[4])
      dextgps <- c(dextgps, dextgp.mle)
      if (plots) {
        qextgp.mle <- qextgp(p = c(1:length(data))/(length(data) + 
                                                      1), type = 3, kappa = fit.mle[1], delta = fit.mle[2], 
                             sigma = fit.mle[3], xi = fit.mle[4])
        qextgps <- c(qextgps, qextgp.mle)
        if (confint) {
          q.mle.boot <- mapply(FUN = qextgp, p = list(c(1:length(data))/(length(data) + 
                                                                           1)), type = list(3), kappa = as.list(fit.mle.boot$t[, 
                                                                                                                               1]), delta = as.list(fit.mle.boot$t[, 2]), 
                               sigma = as.list(fit.mle.boot$t[, 3]), xi = as.list(fit.mle.boot$t[, 
                                                                                                 4]))
          q.mle.L <- apply(q.mle.boot, 1, quantile, 0.025, 
                           na.rm = TRUE)
          q.mle.U <- apply(q.mle.boot, 1, quantile, 0.975, 
                           na.rm = TRUE)
        }
      }
    }
    else if (model == 4) {
      res_temp <- new_fit_extgp_ml(x = data, type = 4, prob0 = init[1], 
                                  kappa0 = init[2], delta0 = init[3], sigma0 = init[4], 
                                  xi0 = init[5], censoring = censoring, rounded = rounded)
      fit.mle <- res_temp$thetahat
      if (confint) {
        fit.mle.boot <- boot::boot(data = data, statistic = new_fit_extgp_ml.boot, 
                                   R = R, type = 4, prob0 = init[1], kappa0 = init[2], 
                                   delta0 = init[3], sigma0 = init[4], xi0 = init[5], 
                                   censoring = censoring, rounded = rounded, parallel = "multicore", 
                                   ncpus = ncpus)
        CI.mle.prob <- boot::boot.ci(boot.out = fit.mle.boot, 
                                     index = 1, type = "perc")$perc[4:5]
        CI.mle.kappa <- boot::boot.ci(boot.out = fit.mle.boot, 
                                      index = 2, type = "perc")$perc[4:5]
        CI.mle.delta <- boot::boot.ci(boot.out = fit.mle.boot, 
                                      index = 3, type = "perc")$perc[4:5]
        CI.mle.sigma <- boot::boot.ci(boot.out = fit.mle.boot, 
                                      index = 4, type = "perc")$perc[4:5]
        CI.mle.xi <- boot::boot.ci(boot.out = fit.mle.boot, 
                                   index = 5, type = "perc")$perc[4:5]
        CIs.mle <- cbind(CI.mle.prob, CI.mle.kappa, CI.mle.delta, 
                         CI.mle.sigma, CI.mle.xi)
      }
      dextgp.mle <- dextgp(x = x, type = 4, prob = fit.mle[1], 
                           kappa = fit.mle[2], delta = fit.mle[3], sigma = fit.mle[4], 
                           xi = fit.mle[5])
      dextgps <- c(dextgps, dextgp.mle)
      if (plots) {
        qextgp.mle <- qextgp(p = c(1:length(data))/(length(data) + 
                                                      1), type = 4, prob = fit.mle[1], kappa = fit.mle[2], 
                             delta = fit.mle[3], sigma = fit.mle[4], xi = fit.mle[5])
        qextgps <- c(qextgps, qextgp.mle)
        if (confint) {
          q.mle.boot <- mapply(FUN = qextgp, p = list(c(1:length(data))/(length(data) + 
                                                                           1)), type = list(4), prob = as.list(fit.mle.boot$t[, 
                                                                                                                              1]), kappa = as.list(fit.mle.boot$t[, 2]), 
                               delta = as.list(fit.mle.boot$t[, 3]), sigma = as.list(fit.mle.boot$t[, 
                                                                                                    4]), xi = as.list(fit.mle.boot$t[, 5]))
          q.mle.L <- apply(q.mle.boot, 1, quantile, 0.025, 
                           na.rm = TRUE)
          q.mle.U <- apply(q.mle.boot, 1, quantile, 0.975, 
                           na.rm = TRUE)
        }
      }
    }
  }
  if (any(method == "mle")) {
    fits <- list(mle = fit.mle, nll = res_temp$nll, aic = 2*length(fit.mle) + 2*res_temp$nll)
    if (confint) {
      CIs <- list(mle = CIs.mle)
    }
    else {
      CIs <- NULL
    }
  }
  if (plots) {
    oldpar <- par(no.readonly = TRUE)
    on.exit(par(oldpar))
    mat <- matrix(c(1:(1 + plots)), nrow = 1, ncol = 1 + 
                    plots, byrow = TRUE)
    layout(mat)
    par(mar = c(4, 4, 1, 1))
    hist(data, breaks = c(0:30) * max(data + 0.1)/30, freq = FALSE, 
         xlim = range(x), xlab = "Rainfall amounts [mm]", 
         ylab = "Density", main = "", col = "lightgrey")
    dens <- density(data, from = 0)
    lines(dens$x, dens$y, col = "black")
    abline(v = censoring, col = "lightgrey")
    if (any(method == "pwm")) {
      lines(x, dextgp.pwm, col = "red", lty = 2)
    }
    if (any(method == "mle")) {
      lines(x, dextgp.mle, col = "blue")
    }
    if (any(method == "pwm")) {
      plot(data, qextgp.pwm, asp = 1, xlab = "Empirical quantiles", 
           ylab = "Fitted quantiles", ylim = range(qextgps, 
                                                   na.rm = TRUE), type = "n")
    }
    else {
      if (any(method == "mle")) {
        plot(data, qextgp.mle, asp = 1, xlab = "Empirical quantiles", 
             ylab = "Fitted quantiles", ylim = range(qextgps, 
                                                     na.rm = TRUE), type = "n")
      }
    }
    if (confint) {
      if (any(method == "pwm")) {
        polygon(x = c(sort(data), sort(data, decreasing = TRUE)), 
                y = c(q.pwm.L, q.pwm.U[length(q.pwm.U):1]), 
                col = rgb(1, 0, 0, alpha = 0.1), lty = 2, border = rgb(1, 
                                                                       0, 0, alpha = 0.5))
      }
      if (any(method == "mle")) {
        polygon(x = c(sort(data), sort(data, decreasing = TRUE)), 
                y = c(q.mle.L, q.mle.U[length(q.mle.U):1]), 
                col = rgb(0, 0, 1, alpha = 0.1), lty = 1, border = rgb(0, 
                                                                       0, 1, alpha = 0.5))
      }
    }
    if (any(method == "pwm")) {
      lines(sort(data), qextgp.pwm, lty = 2, type = "b", 
            pch = 20, col = 2)
    }
    if (any(method == "mle")) {
      lines(sort(data), qextgp.mle, lty = 1, type = "b", 
            pch = 20, col = 4)
    }
    abline(0, 1, col = "lightgrey")
  }
  return(list(fit = fits, confint = CIs))
}
