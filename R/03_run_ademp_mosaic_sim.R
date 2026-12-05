# ==============================================================================
# 03_run_ademp_mosaic_sim.R
# ADEMP-Structured Monte Carlo Simulation Runner (mac-mini parallel-ready)
# ==============================================================================

library(parallel)

source("R/01_sepd_mosaic.R")
source("R/02_tests_and_metrics.R")

# --- Configuration ---
# Set TEST_MODE = FALSE when running on the mac-mini for production!
TEST_MODE <- FALSE

if (TEST_MODE) {
  MOSAIC_M     <- 7          # 7 x 7 = 49 distributions
  SAMPLE_SIZES <- c(30, 500) # Subset for quick local verification
  EFFECT_SIZES <- c(0, 0.20) # Null + Small effect
  B_REPS       <- 20         # Quick test replications
  RUN_PERM     <- TRUE
  R_PERM       <- 100
  N_CORES      <- max(1L, detectCores() - 1L)
} else {
  MOSAIC_M     <- 25         # 25 x 25 = 625 distributions
  SAMPLE_SIZES <- c(15, 30, 100, 500, 5000, 50000)
  EFFECT_SIZES <- c(0, 0.03, 0.05, 0.20, 0.50)
  B_REPS       <- 1000       # MCSE <= 0.0069
  RUN_PERM     <- FALSE
  R_PERM       <- 0
  N_CORES      <- max(1L, detectCores() - 1L)
}

# RUN_N (env, comma list): only these sizes are computed; others are loaded
# from checkpoints if present, otherwise skipped. Unset = compute all missing.
RUN_N <- { v <- Sys.getenv("RUN_N"); if (v == "") NULL else as.numeric(strsplit(v, ",")[[1]]) }

RNGkind("L'Ecuyer-CMRG")
set.seed(2026)

dir.create("checkpoints", showWarnings = FALSE)

# Build Mosaic Grid
mosaic_grid <- build_mosaic_grid(m = MOSAIC_M)
cat(sprintf("Starting ADEMP Mosaic Simulation | Grid: %dx%d (%d dists) | B=%d | Cores=%d\n",
            MOSAIC_M, MOSAIC_M, nrow(mosaic_grid), B_REPS, N_CORES))

# Worker function for a single (distribution, n) cell across all effect sizes
run_cell <- function(cell_idx, grid_df, n_val, d_vals, B, run_perm, R_perm) {
  alpha_param <- grid_df$alpha[cell_idx]
  p_param     <- grid_df$p[cell_idx]
  
  cell_results <- list()
  
  # First compute H0 (d = 0) to get empirical Type I error for Penalized Power
  p_mat_h0 <- replicate(B, {
    x <- rsepd(n_val, alpha = alpha_param, p = p_param, mu = 0, sigma = 1)
    y <- rsepd(n_val, alpha = alpha_param, p = p_param, mu = 0, sigma = 1)
    run_ind_tests(x, y, run_perm = (run_perm && n_val <= 5000), R_perm = R_perm)
  })
  
  type1_rates <- rowMeans(p_mat_h0 < 0.05, na.rm = TRUE)
  test_names  <- names(type1_rates)
  
  for (d_val in d_vals) {
    if (d_val == 0) {
      rej_rates <- type1_rates
    } else {
      p_mat_h1 <- replicate(B, {
        x <- rsepd(n_val, alpha = alpha_param, p = p_param, mu = 0, sigma = 1)
        y <- rsepd(n_val, alpha = alpha_param, p = p_param, mu = d_val, sigma = 1)
        run_ind_tests(x, y, run_perm = (run_perm && n_val <= 5000), R_perm = R_perm)
      })
      rej_rates <- rowMeans(p_mat_h1 < 0.05, na.rm = TRUE)
    }
    
    pen_power <- mapply(calc_penalized_power, power_val = rej_rates, type1_err = type1_rates)
    
    df_out <- data.frame(
      alpha_idx = grid_df$alpha_idx[cell_idx],
      p_idx     = grid_df$p_idx[cell_idx],
      alpha     = alpha_param,
      p         = p_param,
      is_normal = grid_df$is_normal[cell_idx],
      n         = n_val,
      d         = d_val,
      method    = test_names,
      rej_rate  = as.numeric(rej_rates),
      type1_err = as.numeric(type1_rates),
      pen_power = as.numeric(pen_power),
      stringsAsFactors = FALSE
    )
    cell_results[[as.character(d_val)]] <- df_out
  }
  
  do.call(rbind, cell_results)
}

# Run across all sample sizes and mosaic cells with per-n checkpointing
all_results <- list()
t_start_all <- Sys.time()

for (n_val in SAMPLE_SIZES) {
  ckpt_file <- sprintf("checkpoints/res_%s_n%d.rds",
                       ifelse(TEST_MODE, "test", "full"), n_val)
  if (file.exists(ckpt_file)) {
    cat(sprintf("  Loading existing checkpoint for n = %d (%s)\n", n_val, ckpt_file))
    all_results[[as.character(n_val)]] <- readRDS(ckpt_file)
    next
  }
  
  if (!is.null(RUN_N) && !(n_val %in% RUN_N)) {
    cat(sprintf("  Skipping %d (not in RUN_N, no checkpoint)\n", n_val)); next
  }
  cat(sprintf("  Running n = %d...\n", n_val))
  t0 <- Sys.time()
  res_list <- mclapply(
    seq_len(nrow(mosaic_grid)),
    run_cell,
    grid_df = mosaic_grid,
    n_val = n_val,
    d_vals = EFFECT_SIZES,
    B = B_REPS,
    run_perm = RUN_PERM,
    R_perm = R_PERM,
    mc.cores = N_CORES,
    mc.set.seed = TRUE
  )
  df_n <- do.call(rbind, res_list)
  saveRDS(df_n, ckpt_file)
  all_results[[as.character(n_val)]] <- df_n
  cat(sprintf("  Completed & checkpointed n = %d in %.1f sec\n",
              n_val, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

final_df <- do.call(rbind, all_results)
rownames(final_df) <- NULL

out_rds <- ifelse(TEST_MODE, "results/rds/results_mosaic_test.rds", "results/rds/results_mosaic_full.rds")
out_csv <- ifelse(TEST_MODE, "results/csv/results_mosaic_test.csv", "results/csv/results_mosaic_full.csv")
saveRDS(final_df, out_rds)
write.csv(final_df, out_csv, row.names = FALSE)
cat(sprintf("Saved results to %s and %s (%d rows).\n", out_rds, out_csv, nrow(final_df)))

# Save reproducibility metadata
meta_file <- ifelse(TEST_MODE, "results/simulation_metadata_test.txt", "results/simulation_metadata_full.txt")
sink(meta_file)
cat("=== ADEMP Mosaic Simulation Metadata ===\n")
cat("Started :", format(t_start_all), "\n")
cat("Finished:", format(Sys.time()), "\n")
cat("TEST_MODE:", TEST_MODE, "\n")
cat("MOSAIC_M:", MOSAIC_M, "\n")
cat("B_REPS:", B_REPS, "\n")
cat("N_CORES:", N_CORES, "\n")
cat("RNGkind:", paste(RNGkind(), collapse = ", "), "\n\n")
print(sessionInfo())
sink()
