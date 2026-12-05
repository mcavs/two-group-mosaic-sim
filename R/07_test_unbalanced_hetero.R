# ==============================================================================
# 07_test_unbalanced_hetero.R
# Type I Error Mosaic under Unbalanced Sample Sizes (n1=20, n2=80) &
# Heteroscedasticity (sd1=1, sd2=3) across 25x25 SEPD Grid (B = 1,000)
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
B_reps  <- 1000
n1 <- 20; n2 <- 80
sd1 <- 1; sd2 <- 3

cat(sprintf("Running Unbalanced/Hetero Type I error (n1=%d, n2=%d, sd1=%d, sd2=%d, B=%d) on %d cores...\n",
            n1, n2, sd1, sd2, B_reps, n_cores))
t0 <- Sys.time()

res_list <- mclapply(seq_len(nrow(grid_25)), function(idx) {
  a <- grid_25$alpha[idx]
  p <- grid_25$p[idx]
  p_mat <- replicate(B_reps, {
    x <- rsepd(n1, alpha = a, p = p, mu = 0, sigma = sd1)
    y <- rsepd(n2, alpha = a, p = p, mu = 0, sigma = sd2)
    run_ind_tests(x, y, run_perm = FALSE)
  })
  t1 <- rowMeans(p_mat < 0.05, na.rm = TRUE)
  data.frame(
    alpha_idx = grid_25$alpha_idx[idx],
    p_idx     = grid_25$p_idx[idx],
    alpha     = a,
    p         = p,
    is_normal = grid_25$is_normal[idx],
    method    = names(t1),
    type1_err = as.numeric(t1),
    stringsAsFactors = FALSE
  )
}, mc.cores = n_cores, mc.set.seed = TRUE)

df_uh <- do.call(rbind, res_list)
method_labels <- c(
  student      = "Student t",
  welch        = "Welch t",
  gunver_log_t = "Gunver Log-t",
  yuen         = "Yuen (20% trim)",
  log_yuen     = "Log-Yuen",
  wilcoxon     = "Wilcoxon / MW"
)
df_uh$method <- factor(df_uh$method, levels = names(method_labels), labels = method_labels)

cat(sprintf("Completed in %.1f sec.\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

p_out <- plot_mosaic_panel(
  df_uh,
  metric = "type1_err",
  title_text = "Type I Error Mosaic: Unbalanced & Heteroscedastic (n1=20, n2=80, sd1=1, sd2=3, B=1000)"
) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.key.width = unit(2.5, "cm"),
    legend.key.height = unit(0.45, "cm")
  ) +
  labs(fill = NULL)

ggsave(fig_file("05_validation", "mosaic_type1_error_unbalanced_hetero.png"), p_out, width = 12, height = 8.5, dpi = 300)
cat("Saved figures/05_validation/mosaic_type1_error_unbalanced_hetero.png\n")
