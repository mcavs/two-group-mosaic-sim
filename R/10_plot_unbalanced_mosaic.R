# ==============================================================================
# 10_plot_unbalanced_mosaic.R
# Generates 25x25 Mosaic Heatmaps for Unbalanced Sample Sizes (1:2, 1:3, 1:4)
# ==============================================================================

library(ggplot2)
source("R/04_plot_mosaic.R")

df <- readRDS("results/rds/results_mosaic_unbalanced.rds")

method_labels <- c(
  student      = "Student t",
  welch        = "Welch t",
  gunver_log_t = "Gunver Log-t",
  yuen         = "Yuen",
  log_yuen     = "Log-Yuen",
  wilcoxon     = "Wilcoxon"
)
df$method <- factor(df$method, levels = names(method_labels), labels = method_labels)

# Reuse plot_mosaic_grid_all_n by mapping N_total / 2 -> n
df$n <- df$N_total / 2  # label as per-group n (matches balanced design: N = 30 -> n = 15)

for (r_name in unique(df$ratio)) {
  r_tag <- gsub(":", "_", r_name)
  df_r <- df[df$ratio == r_name, ]
  
  # Type I error (d = 0)
  p_t1 <- plot_mosaic_grid_all_n(
    df_r[df_r$d == 0, ],
    metric = "type1_err",
    title_text = sprintf("Type I Error Mosaic: Unbalanced %s (25x25 SEPD Grid, d = 0.00)", r_name)
  )
  ggsave(fig_file("02_unbalanced", "type1_error", sprintf("mosaic_type1_error_%s.png", r_tag)),
         p_t1, width = 14, height = 14.5, dpi = 300)
  
  # Power and Penalized Power for each d > 0
  for (d_val in c(0.03, 0.05, 0.20, 0.50)) {
    d_tag <- gsub("\\.", "", sprintf("%.2f", d_val))
    
    p_pp <- plot_mosaic_grid_all_n(
      df_r[df_r$d == d_val, ],
      metric = "pen_power",
      title_text = sprintf("Penalized Power Mosaic: Unbalanced %s (25x25 SEPD Grid, d = %.2f)", r_name, d_val)
    )
    ggsave(fig_file("02_unbalanced", "penalized_power", sprintf("mosaic_penalized_power_%s_d%s.png", r_tag, d_tag)),
           p_pp, width = 14, height = 14.5, dpi = 300)
    
    p_pw <- plot_mosaic_grid_all_n(
      df_r[df_r$d == d_val, ],
      metric = "rej_rate",
      title_text = sprintf("Statistical Power Mosaic: Unbalanced %s (25x25 SEPD Grid, d = %.2f)", r_name, d_val)
    )
    ggsave(fig_file("02_unbalanced", "power", sprintf("mosaic_power_%s_d%s.png", r_tag, d_tag)),
           p_pw, width = 14, height = 14.5, dpi = 300)
  }
}

cat("All 27 unbalanced Mosaic figures saved in figures/02_unbalanced/\n")
