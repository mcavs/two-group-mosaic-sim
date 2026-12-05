# ==============================================================================
# 01_sepd_mosaic.R
# Skewed Exponential Power Distribution (SEPD) & Mosaic Grid Generator
# Based on Sánchez-Espigares, Grima, & Marco-Almagro (2018),
# "Visualizing Type II Error in Normality Tests", The American Statistician.
# ==============================================================================

# Normalization constant K(p)
sepd_K <- function(p) {
  1 / (2 * p^(1 / p) * gamma(1 + 1 / p))
}

# Theoretical mean A and standard deviation B of standard SEPD(0, 1, alpha, p)
# Equations (2) and (3) from Zhu & Zinde-Walsh (2009) / Sánchez-Espigares (2018)
sepd_moments <- function(alpha, p) {
  Kp <- sepd_K(p)
  A <- (1 / Kp) * ((1 - 2 * alpha) * p * gamma(2 / p)) / (gamma(1 / p)^2)
  var_x <- (1 / (Kp^2)) * ((3 * alpha^2 - 3 * alpha + 1) * p^2 * gamma(3 / p)) / (gamma(1 / p)^3) - A^2
  B <- sqrt(var_x)
  list(A = A, B = B)
}

# Random number generator for standardized SEPD(mu = 0, sigma = 1, alpha, p)
# Uses the mixture of two Gamma-transformed half-lines representation:
# |X| / (2*alpha) ~ (p * Gamma(1/p, 1))^(1/p) with prob alpha (negative side)
# |X| / (2*(1-alpha)) ~ (p * Gamma(1/p, 1))^(1/p) with prob 1-alpha (positive side)
rsepd <- function(n, alpha = 0.5, p = 2, mu = 0, sigma = 1) {
  if (alpha < 0 || alpha > 1) stop("alpha must be in [0, 1]")
  if (p <= 0) stop("p must be > 0")
  
  # Draw sign: negative with probability alpha, positive with 1 - alpha
  is_neg <- runif(n) < alpha
  g <- rgamma(n, shape = 1 / p, rate = 1)
  mag <- (p * g)^(1 / p)
  
  xz <- ifelse(is_neg, -2 * alpha * mag, 2 * (1 - alpha) * mag)
  
  # Standardize to exact mean = mu, sd = sigma
  mom <- sepd_moments(alpha, p)
  y <- mu + sigma * ((xz - mom$A) / mom$B)
  return(y)
}

# Generate m x m Mosaic Grid of (alpha, p) parameters
# m must be an odd integer (e.g., 7 or 49) so Normal(alpha=0.5, p=2) is centered.
build_mosaic_grid <- function(m = 7, alpha_min = 0, alpha_max = 1) {
  if (m %% 2 == 0) stop("m must be odd so Normal (alpha=0.5, p=2) is at the center.")
  
  # Skewness values: equidistant in [alpha_min, alpha_max]
  alphas <- seq(alpha_min, alpha_max, length.out = m)
  
  # Kurtosis values: p from 1 (double exponential) to 50 (near-uniform),
  # with p = 2 (Normal) at the center index (m + 1) / 2
  mid <- (m + 1) / 2
  j <- (log(50) / log(2))^(1 / (mid - 1))
  
  p_vals <- numeric(m)
  p_vals[1] <- 1
  if (mid > 2) {
    for (k in 2:(mid - 1)) {
      p_vals[k] <- 2^(1 / (j^(mid - k)))
    }
  }
  p_vals[mid] <- 2
  for (k in (mid + 1):m) {
    p_vals[k] <- 2^(j^(k - mid))
  }
  
  grid <- expand.grid(alpha_idx = 1:m, p_idx = 1:m)
  grid$alpha <- alphas[grid$alpha_idx]
  grid$p <- p_vals[grid$p_idx]
  grid$is_normal <- (grid$alpha_idx == mid & grid$p_idx == mid)
  return(grid)
}

# Quantile function of standardized SEPD(mu, sigma, alpha, p)
# Inverts the two-sided Gamma mixture used in rsepd():
#   P(X < 0) = alpha; |X|/(2*alpha) or |X|/(2*(1-alpha)) ~ (p * Gamma(1/p, 1))^(1/p)
qsepd <- function(u, alpha = 0.5, p = 2, mu = 0, sigma = 1) {
  mag <- function(q) (p * qgamma(q, shape = 1 / p, rate = 1))^(1 / p)
  xz <- numeric(length(u))
  neg <- u < alpha
  if (any(neg))  xz[neg]  <- -2 * alpha * mag(1 - u[neg] / alpha)
  if (any(!neg)) xz[!neg] <-  2 * (1 - alpha) * mag((u[!neg] - alpha) / (1 - alpha))
  mom <- sepd_moments(alpha, p)
  mu + sigma * ((xz - mom$A) / mom$B)
}
