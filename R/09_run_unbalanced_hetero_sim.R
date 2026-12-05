# ==============================================================================
# 09_run_unbalanced_hetero_sim.R
# ADEMP Mosaic Simulation: Unbalanced Sample Sizes (1:2, 1:3, 1:4) +
# Heterogeneous Variances (1:2, 1:3, 1:4; Direct & Inverse Pairing)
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
SAMP_RATIOS  <- c("1:2" = 2, "1:3" = 3, "1:4" = 4)
VAR_RATIOS   <- c("1:2" = 2, "1:3" = 3, "1:4" = 4)
PAIRINGS     <- c("direct", "inverse")
EFFECT_SIZES <- c(0, 0.03, 0.05, 0.20, 0.50)
B_REPS       <- 1000
N_CORES      <- max(1L, detectCores() - 1L)

dir.create("checkpoints_unbal_hetero", showWarnings = FALSE)
mosaic_grid <- build_mosaic_grid(m = MOSAIC_M, alpha_min = 0, alpha_max = 1)

cat(sprintf("Starting Unbalanced+Hetero ADEMP Mosaic Simulation | Grid: %dx%d | B=%d | Cores=%d\n",
            MOSAIC_M, MOSAIC_M, B_REPS, N_CORES))

run_uh_cell <- function(cell_idx, grid_df, n1, n2, sd1, sd2, d_vals, B) {
  alpha_param <- grid_df$alpha[cell_idx]
  p_param     <- grid_df$p[cell_idx]
  
  p_mat_h0 <- replicate(B, {
    x <- rsepd(n1, alpha = alpha_param, p = p_param, mu = 0, sigma = sd1)
    y <- rsepd(n2, alpha = alpha_param, p = p_param, mu = 0, sigma = sd2)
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
        x <- rsepd(n1, alpha = alpha_param, p = p_param, mu = 0, sigma = sd1)
        y <- rsepd(n2, alpha = alpha_param, p = p_param, mu = d_val, sigma = sd2)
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
      sd1       = sd1,
      sd2       = sd2,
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
for (s_name in names(SAMP_RATIOS)) {
  ks <- SAMP_RATIOS[[s_name]]
  for (v_name in names(VAR_RATIOS)) {
    kv <- VAR_RATIOS[[v_name]]
    for (pair_type in PAIRINGS) {
      sd1 <- ifelse(pair_type == "direct", 1, sqrt(kv))
      sd2 <- ifelse(pair_type == "direct", sqrt(kv), 1)
      
      for (N_val in TOTAL_N) {
        n1 <- round(N_val / (1 + ks))
        n2 <- N_val - n1
        tag <- sprintf("%s_v%s_%s_N%d", gsub(":", "_", s_name), gsub(":", "_", v_name), pair_type, N_val)
        ckpt_file <- sprintf("checkpoints_unbal_hetero/res_%s.rds", tag)
        
        if (file.exists(ckpt_file)) {
          cat(sprintf("  Loading checkpoint %s\n", tag))
          all_results[[tag]] <- readRDS(ckpt_file)
          next
        }
        
        if (!is.null(RUN_N) && !(N_val %in% RUN_N)) {
          cat(sprintf("  Skipping %d (not in RUN_N, no checkpoint)\n", N_val)); next
        }
        cat(sprintf("  Running %s (n1=%d, n2=%d, sd1=%.2f, sd2=%.2f)...\n", tag, n1, n2, sd1, sd2))
        t0 <- Sys.time()
        res_list <- mclapply(
          seq_len(nrow(mosaic_grid)),
          run_uh_cell,
          grid_df = mosaic_grid,
          n1 = n1, n2 = n2, sd1 = sd1, sd2 = sd2,
          d_vals = EFFECT_SIZES, B = B_REPS,
          mc.cores = N_CORES, mc.set.seed = TRUE
        )
        df_sub <- do.call(rbind, res_list)
        df_sub$samp_ratio <- s_name
        df_sub$var_ratio  <- v_name
        df_sub$pairing    <- pair_type
        saveRDS(df_sub, ckpt_file)
        all_results[[tag]] <- df_sub
        cat(sprintf("  Completed %s in %.1f sec\n", tag, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
      }
    }
  }
}

final_df <- do.call(rbind, all_results)
rownames(final_df) <- NULL
saveRDS(final_df, "results/rds/results_mosaic_unbalanced_hetero.rds")
# gzip: plain CSV (~215 MB) exceeds GitHub's 100 MB file limit
write.csv(final_df, gzfile("results/csv/results_mosaic_unbalanced_hetero.csv.gz"), row.names = FALSE)
cat(sprintf("Saved results_mosaic_unbalanced_hetero.rds & .csv (%d rows).\n", nrow(final_df)))
