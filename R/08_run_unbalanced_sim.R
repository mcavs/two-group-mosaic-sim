# ==============================================================================
# 08_run_unbalanced_sim.R
# ADEMP Mosaic Simulation for Unbalanced Group Ratios (1:2, 1:3, 1:4)
# Total N in {60, 200, 1000, 10000} (excluding N = 100,000)
# ==============================================================================

library(parallel)

source("R/01_sepd_mosaic.R")
source("R/02_tests_and_metrics.R")

# RUN_N (env, comma list): only these sizes are computed; others are loaded
# from checkpoints if present, otherwise skipped. Unset = compute all missing.
RUN_N <- { v <- Sys.getenv("RUN_N"); if (v == "") NULL else as.numeric(strsplit(v, ",")[[1]]) }

RNGkind("L'Ecuyer-CMRG")
set.seed(2026)

MOSAIC_M     <- 25
TOTAL_N      <- c(30, 60, 200, 1000, 10000)
RATIOS       <- c("1:2" = 2, "1:3" = 3, "1:4" = 4)
EFFECT_SIZES <- c(0, 0.03, 0.05, 0.20, 0.50)
B_REPS       <- 1000
N_CORES      <- max(1L, detectCores() - 1L)

dir.create("checkpoints_unbal", showWarnings = FALSE)
mosaic_grid <- build_mosaic_grid(m = MOSAIC_M, alpha_min = 0, alpha_max = 1)

cat(sprintf("Starting Unbalanced ADEMP Mosaic Simulation | Grid: %dx%d | B=%d | Cores=%d\n",
            MOSAIC_M, MOSAIC_M, B_REPS, N_CORES))

run_unbal_cell <- function(cell_idx, grid_df, n1, n2, d_vals, B) {
  alpha_param <- grid_df$alpha[cell_idx]
  p_param     <- grid_df$p[cell_idx]
  
  p_mat_h0 <- replicate(B, {
    x <- rsepd(n1, alpha = alpha_param, p = p_param, mu = 0, sigma = 1)
    y <- rsepd(n2, alpha = alpha_param, p = p_param, mu = 0, sigma = 1)
    run_ind_tests(x, y, run_perm = FALSE)
  })
  type1_rates <- rowMeans(p_mat_h0 < 0.05, na.rm = TRUE)
  test_names  <- names(type1_rates)
  
  cell_results <- list()
  for (d_val in d_vals) {
    if (d_val == 0) {
      rej_rates <- type1_rates
    } else {
      p_mat_h1 <- replicate(B, {
        x <- rsepd(n1, alpha = alpha_param, p = p_param, mu = 0, sigma = 1)
        y <- rsepd(n2, alpha = alpha_param, p = p_param, mu = d_val, sigma = 1)
        run_ind_tests(x, y, run_perm = FALSE)
      })
      rej_rates <- rowMeans(p_mat_h1 < 0.05, na.rm = TRUE)
    }
    
    pen_power <- mapply(calc_penalized_power, power_val = rej_rates, type1_err = type1_rates)
    
    cell_results[[as.character(d_val)]] <- data.frame(
      alpha_idx = grid_df$alpha_idx[cell_idx],
      p_idx     = grid_df$p_idx[cell_idx],
      alpha     = alpha_param,
      p         = p_param,
      is_normal = grid_df$is_normal[cell_idx],
      N_total   = n1 + n2,
      n1        = n1,
      n2        = n2,
      d         = d_val,
      method    = test_names,
      rej_rate  = as.numeric(rej_rates),
      type1_err = as.numeric(type1_rates),
      pen_power = as.numeric(pen_power),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, cell_results)
}

all_results <- list()
t_start_all <- Sys.time()

for (r_name in names(RATIOS)) {
  k <- RATIOS[[r_name]]
  for (N_val in TOTAL_N) {
    n1 <- round(N_val / (1 + k))
    n2 <- N_val - n1
    ckpt_file <- sprintf("checkpoints_unbal/res_%s_N%d.rds", gsub(":", "_", r_name), N_val)
    
    if (file.exists(ckpt_file)) {
      cat(sprintf("  Loading checkpoint for ratio %s, N=%d (%d, %d)\n", r_name, N_val, n1, n2))
      df_sub <- readRDS(ckpt_file)
      all_results[[paste0(r_name, "_", N_val)]] <- df_sub
      next
    }
    
    if (!is.null(RUN_N) && !(N_val %in% RUN_N)) {
      cat(sprintf("  Skipping %d (not in RUN_N, no checkpoint)\n", N_val)); next
    }
    cat(sprintf("  Running ratio %s | N=%d (n1=%d, n2=%d)...\n", r_name, N_val, n1, n2))
    t0 <- Sys.time()
    res_list <- mclapply(
      seq_len(nrow(mosaic_grid)),
      run_unbal_cell,
      grid_df = mosaic_grid,
      n1 = n1,
      n2 = n2,
      d_vals = EFFECT_SIZES,
      B = B_REPS,
      mc.cores = N_CORES,
      mc.set.seed = TRUE
    )
    df_sub <- do.call(rbind, res_list)
    df_sub$ratio <- r_name
    saveRDS(df_sub, ckpt_file)
    all_results[[paste0(r_name, "_", N_val)]] <- df_sub
    cat(sprintf("  Completed %s N=%d in %.1f sec\n", r_name, N_val,
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
}

final_df <- do.call(rbind, all_results)
rownames(final_df) <- NULL
saveRDS(final_df, "results/rds/results_mosaic_unbalanced.rds")
write.csv(final_df, "results/csv/results_mosaic_unbalanced.csv", row.names = FALSE)
cat(sprintf("Saved results_mosaic_unbalanced.rds & .csv (%d rows).\n", nrow(final_df)))
