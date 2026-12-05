# ==============================================================================
# 13_plot_paired_mosaic.R
# 25x25 Mosaic Heatmaps: Dependent (Paired) Samples, rho in {0.2, 0.5, 0.8}
# ==============================================================================
library(ggplot2)
source("R/04_plot_mosaic.R")

df <- readRDS("results/rds/results_mosaic_paired.rds")

method_labels <- c(paired_t = "Paired t", log_paired_t = "Log Paired t",
                   paired_yuen = "Paired Yuen", log_paired_yuen = "Log Paired Yuen",
                   wilcoxon_sr = "Wilcoxon SR")
df$method <- factor(df$method, levels = names(method_labels), labels = method_labels)

for (rho in sort(unique(df$rho))) {
  tag <- sprintf("rho%02d", round(rho * 10))
  df_r <- df[df$rho == rho, ]
  p <- plot_mosaic_grid_all_n(df_r[df_r$d == 0, ], metric = "type1_err",
         title_text = sprintf("Type I Error Mosaic: Paired, rho = %.1f (25x25 SEPD Grid, d = 0.00)", rho))
  ggsave(fig_file("04_paired", "type1_error", sprintf("mosaic_type1_error_%s.png", tag)), p, width = 14, height = 12.5, dpi = 300)
  for (d_val in c(0.03, 0.05, 0.20, 0.50)) {
    d_tag <- gsub("\\.", "", sprintf("%.2f", d_val))
    sub <- df_r[abs(df_r$d - d_val) < 1e-9, ]
    p <- plot_mosaic_grid_all_n(sub, metric = "pen_power",
           title_text = sprintf("Penalized Power Mosaic: Paired, rho = %.1f (d = %.2f)", rho, d_val))
    ggsave(fig_file("04_paired", "penalized_power", sprintf("mosaic_penalized_power_%s_d%s.png", tag, d_tag)), p, width = 14, height = 12.5, dpi = 300)
    p <- plot_mosaic_grid_all_n(sub, metric = "rej_rate",
           title_text = sprintf("Statistical Power Mosaic: Paired, rho = %.1f (d = %.2f)", rho, d_val))
    ggsave(fig_file("04_paired", "power", sprintf("mosaic_power_%s_d%s.png", tag, d_tag)), p, width = 14, height = 12.5, dpi = 300)
  }
  cat("done", tag, "\n")
}
