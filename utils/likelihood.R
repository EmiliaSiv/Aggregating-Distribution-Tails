### QUASI-ARITHMETIC (ALPHA) POOLING 

# F_alpha(u) = (u^alpha - (1-u)^alpha) / (2 alpha)
pfalpha <- function(x, alpha, eps = 1e-15) {
  x <- pmin(pmax(x, eps), 1 - eps)
  if (abs(alpha) < 1e-10) return(0.5 * (log(x) - log1p(-x)))
  (expm1(alpha * log(x)) - expm1(alpha * log1p(-x))) / (2 * alpha)
}

# f_alpha(u) = 0.5 (u^(alpha-1) + (1-u)^(alpha-1))
dfalpha <- function(x, alpha, eps = 1e-15) {
  x <- pmin(pmax(x, eps), 1 - eps)
  (x^(alpha - 1) + (1 - x)^(alpha - 1)) / 2
}

# Quantile Q_alpha(p) = F_alpha^{-1}(p)
# Domain of u is [0, 1]; p lies in [-1/(2*alpha), 1/(2*alpha)]
qfalpha <- function(prob, alpha, iter = 55) {
  # Exact closed-form solutions for special cases
  if (abs(alpha - 1) < 1e-10) return(pmin(pmax(prob + 0.5, 0), 1))
  if (abs(alpha - 2) < 1e-10) return(pmin(pmax(2 * prob + 0.5, 0), 1))
  if (abs(alpha) < 1e-10)     return(1 / (1 + exp(-2 * prob)))
  
  # Bisection on u in [0, 1]
  lo <- rep(0, length(prob))
  hi <- rep(1, length(prob))
  for (k in seq_len(iter)) {
    mid <- (lo + hi) / 2
    up  <- pfalpha(mid, alpha) < prob
    lo  <- ifelse(up, mid, lo)
    hi  <- ifelse(up, hi, mid)
  }
  (lo + hi) / 2
}
pBalpha <- qfalpha

# b(p) = B'(p) = 1 / f(Q(p))
dBalpha <- function(prob, alpha) {
  1 / dfalpha(qfalpha(prob, alpha), alpha)
}


### EXTGP (mev)

egp_args <- function(est) {
  est  <- as.numeric(est)
  type <- est[1]
  if (!type %in% 0:4) stop("unknown EGP type: ", type)
  args <- list(sigma = est[5], xi = est[6], type = type)
  if (type %in% c(1, 3, 4)) args$kappa <- est[3]
  if (type %in% c(2, 3, 4)) args$delta <- est[4]
  if (type == 4)            args$prob  <- est[2]
  args
}

new_pegp <- function(data, estimates, eps = 1e-10) {
  x <- do.call(mev::pextgp, c(list(data), egp_args(estimates)))
  pmin(pmax(x, eps), 1 - eps)
}

new_degp <- function(data, estimates) {
  d <- do.call(mev::dextgp, c(list(data), egp_args(estimates)))
  bad <- !is.finite(d)
  if (any(bad)) {
    warning(sum(bad), " non-finite EGP density value(s) set to 0")
    d[bad] <- 0
  }
  d
}


### POOLED CDF / DENSITY

pool_terms <- function(y, alpha, w, estimates, eps = 1e-10, density = FALSE) {
  if (nrow(estimates) != length(w))
    stop("nrow(estimates) must equal length(w)")
  
  arg1 <- numeric(length(y))
  arg2 <- numeric(length(y))
  
  for (i in seq_along(w)) {
    x_star <- new_pegp(y, estimates[i, ], eps = eps)
    arg1   <- arg1 + w[i] * pfalpha(x_star, alpha)
    if (density) {
      d_star <- new_degp(y, estimates[i, ])
      arg2   <- arg2 + w[i] * dfalpha(x_star, alpha) * d_star
    }
  }
  list(arg1 = arg1, arg2 = arg2)
}

paggr <- function(y, alpha, w, estimates, eps = 1e-10) {
  tm <- pool_terms(y, alpha, w, estimates, eps)
  pBalpha(tm$arg1, alpha)
}

daggr <- function(y, alpha, w, estimates, eps = 1e-10, dmin = 1e-300) {
  tm <- pool_terms(y, alpha, w, estimates, eps, density = TRUE)
  pmax(dBalpha(tm$arg1, alpha) * tm$arg2, dmin)
}


### PARAMETERISATION

theta2w <- function(theta) {
  m  <- max(0, theta)
  a  <- exp(theta - m)
  w1 <- exp(-m)
  den <- w1 + sum(a)
  c(w1, a) / den
}

w2theta <- function(w) {
  if (any(w <= 0)) stop("w2theta: w must be positive")
  log(w[-1]) - log(w[1])
}

theta2alpha <- function(t) 2 * plogis(t)
alpha2theta <- function(a) qlogis(a / 2)


### LIKELIHOOD

likegpd <- function(theta, y, estimates, eps = 1e-10, dmin = 1e-300) {
  alpha <- theta2alpha(theta[1])
  w     <- theta2w(theta[-1])
  v     <- daggr(y, alpha, w, estimates, eps = eps, dmin = dmin)
  out   <- -sum(log(v))
  if (!is.finite(out)) return(1e10)
  out
}