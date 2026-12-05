# ==============================================================================
# 11_plot_unbalanced_hetero_mosaic.R
# 25x25 Mosaic Heatmaps: Unbalanced samples x Heterogeneous variances
# samp_ratio {1:2,1:3,1:4} x var_ratio {1:2,1:3,1:4} x pairing {direct,inverse}
# ==============================================================================
library(ggplot2)
source("R/04_plot_mosaic.R")

df <- readRDS("results/rds/results_mosaic_unbalanced_hetero.rds")

method_labels <- c(student = "Student t", welch = "Welch t", gunver_log_t = "Gunver Log-t",
                   yuen = "Yuen", log_yuen = "Log-Yuen", wilcoxon = "Wilcoxon")
df$method <- factor(df$method, levels = names(method_labels), labels = method_labels)
df$n <- df$N_total / 2  # label as per-group n (matches balanced design: N = 30 -> n = 15)

combos <- unique(df[, c("samp_ratio", "var_ratio", "pairing")])
for (i in seq_len(nrow(combos))) {
  sr <- combos$samp_ratio[i]; vr <- combos$var_ratio[i]; pr <- combos$pairing[i]
  tag <- sprintf("n%s_v%s_%s", gsub(":", "_", sr), gsub(":", "_", vr), pr)
  sr_dir <- sprintf("n%s", gsub(":", "_", sr))  # subfolder per sample ratio
  lab <- sprintf("n %s, var %s, %s", sr, vr, pr)
  df_c <- df[df$samp_ratio == sr & df$var_ratio == vr & df$pairing == pr, ]

  p <- plot_mosaic_grid_all_n(df_c[df_c$d == 0, ], metric = "type1_err",
         title_text = sprintf("Type I Error Mosaic: %s (25x25 SEPD Grid, d = 0.00)", lab))
  ggsave(fig_file("03_unbalanced_hetero", "type1_error", sprintf("mosaic_type1_error_%s.png", tag)), p, width = 14, height = 14.5, dpi = 300)

  for (d_val in c(0.03, 0.05, 0.20, 0.50)) {
    d_tag <- gsub("\\.", "", sprintf("%.2f", d_val))
    sub <- df_c[abs(df_c$d - d_val) < 1e-9, ]
    p <- plot_mosaic_grid_all_n(sub, metric = "pen_power",
           title_text = sprintf("Penalized Power Mosaic: %s (d = %.2f)", lab, d_val))
    ggsave(fig_file("03_unbalanced_hetero", "penalized_power", sr_dir, sprintf("mosaic_penalized_power_%s_d%s.png", tag, d_tag)), p, width = 14, height = 14.5, dpi = 300)
    p <- plot_mosaic_grid_all_n(sub, metric = "rej_rate",
           title_text = sprintf("Statistical Power Mosaic: %s (d = %.2f)", lab, d_val))
    ggsave(fig_file("03_unbalanced_hetero", "power", sr_dir, sprintf("mosaic_power_%s_d%s.png", tag, d_tag)), p, width = 14, height = 14.5, dpi = 300)
  }
  cat(sprintf("[%d/%d] %s done\n", i, nrow(combos), tag))
}
cat("All hetero mosaic figures saved in figures/03_unbalanced_hetero\n")
