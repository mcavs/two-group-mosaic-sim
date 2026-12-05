# ==============================================================================
# 06_test_b10000_n30.R
# High-precision Type I error check (B = 10,000, n = 30, 25x25 SEPD grid)
# ==============================================================================

library(parallel)
library(ggplot2)

source("R/01_sepd_mosaic.R")
source("R/02_tests_and_metrics.R")
source("R/04_plot_mosaic.R")

RNGkind("L'Ecuyer-CMRG")
set.seed(2026)

grid_25 <- build_mosaic_grid(m = 25, alpha_min = 0, alpha_max = 1)
n_cores <- max(1L, detectCores() - 1L)
B_reps  <- 10000
n_val   <- 30

cat(sprintf("Running Type I error (n=30, B=%d, 25x25=625 dists) on %d cores...\n", B_reps, n_cores))
t0 <- Sys.time()

res_list <- mclapply(seq_len(nrow(grid_25)), function(idx) {
  a <- grid_25$alpha[idx]
  p <- grid_25$p[idx]
  p_mat <- replicate(B_reps, {
    x <- rsepd(n_val, alpha = a, p = p, mu = 0, sigma = 1)
    y <- rsepd(n_val, alpha = a, p = p, mu = 0, sigma = 1)
    run_ind_tests(x, y, run_perm = FALSE)
  })
  t1 <- rowMeans(p_mat < 0.05, na.rm = TRUE)
  data.frame(
    alpha_idx = grid_25$alpha_idx[idx],
    p_idx     = grid_25$p_idx[idx],
    alpha     = a,
    p         = p,
    is_normal = grid_25$is_normal[idx],
    n         = n_val,
    method    = names(t1),
    type1_err = as.numeric(t1),
    stringsAsFactors = FALSE
  )
}, mc.cores = n_cores, mc.set.seed = TRUE)

df_b10k <- do.call(rbind, res_list)
method_labels <- c(
  student      = "Student t",
  welch        = "Welch t",
  gunver_log_t = "Gunver Log-t",
  yuen         = "Yuen (20% trim)",
  log_yuen     = "Log-Yuen",
  wilcoxon     = "Wilcoxon / MW"
)
df_b10k$method <- factor(df_b10k$method, levels = names(method_labels), labels = method_labels)

cat(sprintf("Completed in %.1f sec.\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

p_out <- plot_mosaic_panel(
  df_b10k,
  metric = "type1_err",
  title_text = "Type I Error Mosaic (25x25 SEPD Grid, n = 30, B = 10,000, d = 0.00)"
) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.key.width = unit(2.5, "cm"),
    legend.key.height = unit(0.45, "cm")
  ) +
  labs(fill = NULL)

ggsave(fig_file("05_validation", "mosaic_type1_error_n30_B10000.png"), p_out, width = 12, height = 8.5, dpi = 300)
cat("Saved figures/05_validation/mosaic_type1_error_n30_B10000.png\n")
