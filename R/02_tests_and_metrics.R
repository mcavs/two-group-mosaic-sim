# ==============================================================================
# 02_tests_and_metrics.R
# Independent & Paired Location Tests + Cavus et al. (2021) Penalized Power
# ==============================================================================

# --- Helper: Fast Yuen Independent-Samples Test (with Log-Yuen) ---
yuen_ind_both <- function(x, y, tr = 0.20) {
  n1 <- length(x); n2 <- length(y)
  g1 <- floor(tr * n1); g2 <- floor(tr * n2)
  
  x_sort <- sort(x); y_sort <- sort(y)
  mean_t1 <- mean(x_sort[(g1 + 1):(n1 - g1)])
  mean_t2 <- mean(y_sort[(g2 + 1):(n2 - g2)])
  
  x_win <- x_sort
  if (g1 > 0) {
    x_win[1:g1] <- x_sort[g1 + 1]
    x_win[(n1 - g1 + 1):n1] <- x_sort[n1 - g1]
  }
  y_win <- y_sort
  if (g2 > 0) {
    y_win[1:g2] <- y_sort[g2 + 1]
    y_win[(n2 - g2 + 1):n2] <- y_sort[n2 - g2]
  }
  
  var_w1 <- var(x_win); var_w2 <- var(y_win)
  h1 <- n1 - 2 * g1; h2 <- n2 - 2 * g2
  
  se1 <- ((n1 - 1) * var_w1) / (h1 * (h1 - 1))
  se2 <- ((n2 - 1) * var_w2) / (h2 * (h2 - 1))
  se_diff <- sqrt(se1 + se2)
  
  if (se_diff == 0) return(c(p_yuen = 1, p_log_yuen = 1))
  
  t_yuen <- (mean_t1 - mean_t2) / se_diff
  df_yuen <- (se1 + se2)^2 / (se1^2 / (h1 - 1) + se2^2 / (h2 - 1))
  
  p_yuen <- 2 * pt(-abs(t_yuen), df = df_yuen)
  
  log_pen <- log10(pmax(10, df_yuen))
  t_log_yuen <- sign(t_yuen) * (abs(t_yuen))^(1 / log_pen)
  p_log_yuen <- 2 * pt(-abs(t_log_yuen), df = df_yuen)
  
  c(p_yuen = p_yuen, p_log_yuen = p_log_yuen)
}

# --- Helper: Fast Permutation Test (Raw Means & 20% Trimmed Means) ---
perm_tests_ind <- function(x, y, R = 500, tr = 0.20) {
  n1 <- length(x); n2 <- length(y)
  z <- c(x, y)
  N <- n1 + n2
  
  obs_mean_diff <- abs(mean(x) - mean(y))
  obs_trim_diff <- abs(mean(x, trim = tr) - mean(y, trim = tr))
  
  cnt_mean <- 0L
  cnt_trim <- 0L
  
  for (r in seq_len(R)) {
    idx <- sample.int(N, n1, replace = FALSE)
    g1 <- z[idx]
    g2 <- z[-idx]
    if (abs(mean(g1) - mean(g2)) >= obs_mean_diff) cnt_mean <- cnt_mean + 1L
    if (abs(mean(g1, trim = tr) - mean(g2, trim = tr)) >= obs_trim_diff) cnt_trim <- cnt_trim + 1L
  }
  
  c(
    p_perm_mean = (cnt_mean + 1) / (R + 1),
    p_perm_trim = (cnt_trim + 1) / (R + 1)
  )
}

# --- Run All Independent-Samples Tests ---
run_ind_tests <- function(x, y, run_perm = TRUE, R_perm = 500) {
  # 1. Classical Student t-test
  tt_stud <- t.test(x, y, var.equal = TRUE)
  p_student <- tt_stud$p.value
  
  # 2. Günver log-adjusted t-test
  t_val <- as.numeric(tt_stud$statistic)
  df_s <- as.numeric(tt_stud$parameter)
  log_pen <- log10(pmax(10, df_s))
  t_gunver <- sign(t_val) * (abs(t_val))^(1 / log_pen)
  p_gunver <- 2 * pt(-abs(t_gunver), df = df_s)
  
  # 3. Welch t-test
  p_welch <- t.test(x, y, var.equal = FALSE)$p.value
  
  # 4 & 5. Yuen & Log-Yuen
  y_res <- yuen_ind_both(x, y, tr = 0.20)
  
  # 6. Wilcoxon / Mann-Whitney
  p_wilcox <- suppressWarnings(wilcox.test(x, y)$p.value)
  
  out <- c(
    student = p_student,
    welch = p_welch,
    gunver_log_t = p_gunver,
    yuen = unname(y_res["p_yuen"]),
    log_yuen = unname(y_res["p_log_yuen"]),
    wilcoxon = p_wilcox
  )
  
  if (run_perm) {
    p_res <- perm_tests_ind(x, y, R = R_perm, tr = 0.20)
    out <- c(out, perm_mean = unname(p_res["p_perm_mean"]), perm_trim = unname(p_res["p_perm_trim"]))
  }
  
  return(out)
}

# --- Run All Paired-Samples Tests ---
run_paired_tests <- function(x, y, tr = 0.20) {
  d <- x - y
  n <- length(d)
  
  # 1. Paired Student t
  tt_p <- t.test(d)
  p_paired_t <- tt_p$p.value
  
  # 2. Log-adjusted Paired t
  t_val <- as.numeric(tt_p$statistic)
  df_p <- n - 1
  t_log_p <- sign(t_val) * (abs(t_val))^(1 / log10(pmax(10, df_p)))
  p_log_paired_t <- 2 * pt(-abs(t_log_p), df = df_p)
  
  # 3. Paired Yuen (on difference vector d)
  g <- floor(tr * n)
  d_sort <- sort(d)
  mean_td <- mean(d_sort[(g + 1):(n - g)])
  d_win <- d_sort
  if (g > 0) {
    d_win[1:g] <- d_sort[g + 1]
    d_win[(n - g + 1):n] <- d_sort[n - g]
  }
  h <- n - 2 * g
  se_yd <- sqrt(((n - 1) * var(d_win)) / (h * (h - 1)))
  df_yd <- h - 1
  
  if (se_yd == 0) {
    p_paired_yuen <- 1; p_log_paired_yuen <- 1
  } else {
    t_yd <- mean_td / se_yd
    p_paired_yuen <- 2 * pt(-abs(t_yd), df = df_yd)
    t_log_yd <- sign(t_yd) * (abs(t_yd))^(1 / log10(pmax(10, df_yd)))
    p_log_paired_yuen <- 2 * pt(-abs(t_log_yd), df = df_yd)
  }
  
  # 4. Wilcoxon Signed-Rank
  p_wilcox_sr <- suppressWarnings(wilcox.test(d)$p.value)
  
  c(
    paired_t = p_paired_t,
    log_paired_t = p_log_paired_t,
    paired_yuen = p_paired_yuen,
    log_paired_yuen = p_log_paired_yuen,
    wilcoxon_sr = p_wilcox_sr
  )
}

# --- Cavus et al. (2021) Penalized Power Metric ---
# pi = (1 - beta) / sqrt(1 + |1 - alpha_i / alpha_0|)
calc_penalized_power <- function(power_val, type1_err, alpha0 = 0.05) {
  power_val / sqrt(1 + abs(1 - (type1_err / alpha0)))
}
