# ==============================================================================
# 04_plot_mosaic.R
# Mosaic Heatmaps faithful to Sánchez-Espigares, Grima, & Marco-Almagro (2018)
# ==============================================================================

library(ggplot2)

plot_mosaic_panel <- function(df_sub, metric = "type1_err", title_text = "") {
  # Identify center Normal distribution cell (alpha = 0.5, p = 2)
  normal_pt <- unique(df_sub[df_sub$is_normal, c("alpha_idx", "p_idx")])
  m <- max(df_sub$alpha_idx)
  mid <- (m + 1) / 2
  
  # Key axis breaks matching SEPD parameter values
  alpha_breaks <- c(1, mid, m)
  alpha_labels <- c("0.05", "0.50\n(Normal)", "0.95")
  
  p_breaks <- c(1, mid, m)
  p_labels <- c("1\n(Laplace)", "2\n(Normal)", "50\n(Uniform)")
  
  p <- ggplot(df_sub, aes(x = alpha_idx, y = p_idx, fill = .data[[metric]])) +
    geom_tile(color = "grey85", linewidth = 0.1) +
    # Black square outline around the center Normal distribution
    geom_tile(data = normal_pt, aes(x = alpha_idx, y = p_idx),
              inherit.aes = FALSE, fill = NA, color = "black", linewidth = 0.8) +
    facet_wrap(~ method, ncol = 3) +
    scale_x_continuous(breaks = alpha_breaks, labels = alpha_labels, expand = c(0, 0)) +
    scale_y_continuous(breaks = p_breaks, labels = p_labels, expand = c(0, 0)) +
    coord_equal() +
    labs(
      title = title_text,
      x = expression(paste("Skewness (", alpha, ")")),
      y = expression(paste("Kurtosis (", italic(p), ")")),
      fill = NULL
    ) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      panel.spacing = unit(0.9, "lines"),
      strip.background = element_rect(fill = "grey95", color = "grey70"),
      strip.text = element_text(face = "bold"),
      axis.text = element_text(size = 8.5)
    )
  
  if (metric == "type1_err") {
    # Diverging palette centered at nominal alpha = 0.05
    p <- p + scale_fill_gradient2(
      low = "#2166ac", mid = "#f7f7f7", high = "#b2182b",
      midpoint = 0.05, limits = c(0, 0.10), oob = scales::squish
    )
  } else {
    # Sequential light-to-dark palette faithful to Sánchez-Espigares et al. (2018)
    p <- p + scale_fill_gradientn(
      colours = c("#ffffcc", "#fed976", "#fd8d3c", "#e31a1c", "#800026"),
      limits = c(0, 1)
    )
  }
  
  return(p)
}

plot_mosaic_grid_all_n <- function(df_sub, metric = "type1_err", title_text = "") {
  normal_pt <- unique(df_sub[df_sub$is_normal, c("alpha_idx", "p_idx")])
  m <- max(df_sub$alpha_idx)
  mid <- (m + 1) / 2
  
  df_sub$n_label <- factor(
    paste0("n = ", format(df_sub$n, big.mark = ",", trim = TRUE)),
    levels = paste0("n = ", format(sort(unique(df_sub$n)), big.mark = ",", trim = TRUE))
  )
  
  alpha_breaks <- c(1, 7, mid, 19, m)
  alpha_labels <- c("0", "0.25", "0.50", "0.75", "1")
  
  p_breaks <- c(1, mid, m)
  p_labels <- c("1", "2", "50")
  
  p <- ggplot(df_sub, aes(x = alpha_idx, y = p_idx, fill = .data[[metric]])) +
    geom_tile(color = "grey85", linewidth = 0.08) +
    geom_tile(data = normal_pt, aes(x = alpha_idx, y = p_idx),
              inherit.aes = FALSE, fill = NA, color = "black", linewidth = 0.6) +
    facet_grid(method ~ n_label) +
    scale_x_continuous(breaks = alpha_breaks, labels = alpha_labels, expand = c(0, 0)) +
    scale_y_reverse(breaks = p_breaks, labels = p_labels, expand = c(0, 0)) +
    coord_equal() +
    labs(
      title = title_text,
      x = expression(paste("Skewness (", alpha, ")")),
      y = expression(paste("Kurtosis (", italic(p), ")")),
      fill = NULL
    ) +
    theme_bw(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      panel.spacing = unit(0.9, "lines"),
      strip.background = element_rect(fill = "grey95", color = "grey70"),
      strip.text = element_text(face = "bold", size = 8.5),
      axis.text = element_text(size = 7.5),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.key.width = unit(2.5, "cm"),
      legend.key.height = unit(0.45, "cm")
    )
  
  if (metric == "type1_err") {
    p <- p + scale_fill_gradient2(
      low = "#2166ac", mid = "#f7f7f7", high = "#b2182b",
      midpoint = 0.05, limits = c(0, 0.10), oob = scales::squish
    )
  } else {
    p <- p + scale_fill_gradientn(
      colours = c("#ffffcc", "#fed976", "#fd8d3c", "#e31a1c", "#800026"),
      limits = c(0, 1)
    )
  }
  
  return(p)
}

# Build an output path under figures/ and create its folder if needed
fig_file <- function(...) {
  f <- file.path("figures", ...)
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  f
}
