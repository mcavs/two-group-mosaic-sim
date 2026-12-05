# ==============================================================================
# 05_generate_mosaic_report.R
# Generates 25x25 Mosaic Heatmaps (Sánchez-Espigares et al., 2018) &
# Numerical Summaries for Type I Error and Penalized Power (Cavus et al., 2021)
# ==============================================================================

library(ggplot2)
source("R/04_plot_mosaic.R")

df <- readRDS("results/rds/results_mosaic_full.rds")

# Clean method labels for publication plots
method_labels <- c(
  student      = "Student t",
  welch        = "Welch t",
  gunver_log_t = "Gunver Log-t",
  yuen         = "Yuen",
  log_yuen     = "Log-Yuen",
  wilcoxon     = "Wilcoxon"
)
df$method <- factor(df$method, levels = names(method_labels), labels = method_labels)

# 1. Numerical Summary Table across all 625 SEPD distributions
cat("=== MEAN TYPE I ERROR (d = 0.00) ACROSS 625 SEPD DISTRIBUTIONS ===\n")
df_h0 <- df[df$d == 0, ]
t1_tab <- aggregate(type1_err ~ n + method, data = df_h0, FUN = mean)
print(reshape(t1_tab, idvar = "n", timevar = "method", direction = "wide"), row.names = FALSE)

for (d_val in c(0.05, 0.20, 0.50)) {
  cat(sprintf("\n=== MEAN PENALIZED POWER (d = %.2f) ACROSS 625 SEPD DISTRIBUTIONS ===\n", d_val))
  df_d <- df[df$d == d_val, ]
  pp_tab <- aggregate(pen_power ~ n + method, data = df_d, FUN = mean)
  print(reshape(pp_tab, idvar = "n", timevar = "method", direction = "wide"), row.names = FALSE)
}

# 2. Generate 25x25 Mosaic Plots (all_n grids)
p1_all <- plot_mosaic_grid_all_n(
  df[df$d == 0, ],
  metric = "type1_err",
  title_text = "Type I Error Mosaic Across Sample Sizes (25x25 SEPD Grid, d = 0.00)"
)
ggsave(fig_file("01_balanced", "type1_error", "mosaic_type1_error_all_n.png"), p1_all, width = 15.5, height = 14.5, dpi = 300)

for (d_val in c(0.03, 0.05, 0.20, 0.50)) {
  p_d <- plot_mosaic_grid_all_n(
    df[df$d == d_val, ],
    metric = "pen_power",
    title_text = sprintf("Penalized Power Mosaic Across Sample Sizes (25x25 SEPD Grid, d = %.2f)", d_val)
  )
  fname <- fig_file("01_balanced", "penalized_power", sprintf("mosaic_penalized_power_all_n_d%s.png", gsub("\\.", "", sprintf("%.2f", d_val))))
  ggsave(fname, p_d, width = 15.5, height = 14.5, dpi = 300)
  
  p_pow <- plot_mosaic_grid_all_n(
    df[df$d == d_val, ],
    metric = "rej_rate",
    title_text = sprintf("Statistical Power Mosaic Across Sample Sizes (25x25 SEPD Grid, d = %.2f)", d_val)
  )
  fname_pow <- fig_file("01_balanced", "power", sprintf("mosaic_power_all_n_d%s.png", gsub("\\.", "", sprintf("%.2f", d_val))))
  ggsave(fname_pow, p_pow, width = 15.5, height = 14.5, dpi = 300)
}

cat("\nAll 9 Mosaic figures saved in figures/01_balanced/\n")
