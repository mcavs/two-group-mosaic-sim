# ==============================================================================
# 12_run_paired_sim.R
# ADEMP Mosaic Simulation: Dependent (Paired) Samples
# Gaussian copula (rho in {0.2, 0.5, 0.8}) + SEPD marginals via qsepd()
# Tests: paired_t, log_paired_t, paired_yuen, log_paired_yuen, wilcoxon_sr
# Env overrides for smoke tests: PAIRED_M, PAIRED_B, PAIRED_N (comma list)
# ==============================================================================
library(parallel)
source("R/01_sepd_mosaic.R")
source("R/02_tests_and_metrics.R")

# RUN_N (env, comma list): only these sizes are computed; others are loaded
# from checkpoints if present, otherwise skipped. Unset = compute all missing.
RUN_N <- { v <- Sys.getenv("RUN_N"); if (v == "") NULL else as.numeric(strsplit(v, ",")[[1]]) }

RNGkind("L'Ecuyer-CMRG")
set.seed(2026)

env_num <- function(k, def) { v <- Sys.getenv(k); if (v == "") def else as.numeric(strsplit(v, ",")[[1]]) }
MOSAIC_M     <- env_num("PAIRED_M", 25)
N_PAIRS      <- env_num("PAIRED_N", c(15, 30, 100, 500, 5000))
RHOS         <- c(0.2, 0.5, 0.8)
EFFECT_SIZES <- c(0, 0.03, 0.05, 0.20, 0.50)
B_REPS       <- env_num("PAIRED_B", 1000)
N_CORES      <- max(1L, detectCores() - 1L)
OUT_TAG      <- if (MOSAIC_M == 25 && B_REPS == 1000) "" else "_test"

ckpt_dir <- paste0("checkpoints_paired", OUT_TAG)
dir.create(ckpt_dir, showWarnings = FALSE)
mosaic_grid <- build_mosaic_grid(m = MOSAIC_M, alpha_min = 0, alpha_max = 1)

cat(sprintf("Starting Paired ADEMP Mosaic Simulation | Grid: %dx%d | B=%d | Cores=%d\n",
            MOSAIC_M, MOSAIC_M, B_REPS, N_CORES))

# Correlated SEPD pair: Gaussian copula, identical marginals, y shifted by d (SD units)
r_paired <- function(n, alpha, p, rho, d) {
  z1 <- rnorm(n)
  z2 <- rho * z1 + sqrt(1 - rho^2) * rnorm(n)
  list(x = qsepd(pnorm(z1), alpha, p),
       y = qsepd(pnorm(z2), alpha, p, mu = d))
}

run_paired_cell <- function(cell_idx, grid_df, n, rho, d_vals, B) {
  a <- grid_df$alpha[cell_idx]; pp <- grid_df$p[cell_idx]
  sim_rates <- function(d) {
    pm <- replicate(B, { s <- r_paired(n, a, pp, rho, d); run_paired_tests(s$x, s$y) })
    rowMeans(pm < 0.05, na.rm = TRUE)
  }
  type1 <- sim_rates(0)
  out <- lapply(d_vals, function(d_val) {
    rej <- if (d_val == 0) type1 else sim_rates(d_val)
    data.frame(
      alpha_idx = grid_df$alpha_idx[cell_idx], p_idx = grid_df$p_idx[cell_idx],
      alpha = a, p = pp, is_normal = grid_df$is_normal[cell_idx],
      n = n, rho = rho, d = d_val, method = names(type1),
      rej_rate = as.numeric(rej), type1_err = as.numeric(type1),
      pen_power = as.numeric(mapply(calc_penalized_power, power_val = rej, type1_err = type1)),
      stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

all_results <- list()
for (rho in RHOS) {
  for (n_val in N_PAIRS) {
    tag <- sprintf("rho%02d_n%d", round(rho * 10), n_val)
    ckpt_file <- sprintf("%s/res_%s.rds", ckpt_dir, tag)
    if (file.exists(ckpt_file)) {
      cat(sprintf("  Loading checkpoint %s\n", tag)); all_results[[tag]] <- readRDS(ckpt_file); next
    }
    if (!is.null(RUN_N) && !(n_val %in% RUN_N)) {
      cat(sprintf("  Skipping %d (not in RUN_N, no checkpoint)\n", n_val)); next
    }
    cat(sprintf("  Running %s ...\n", tag)); t0 <- Sys.time()
    res_list <- mclapply(seq_len(nrow(mosaic_grid)), run_paired_cell,
                         grid_df = mosaic_grid, n = n_val, rho = rho,
                         d_vals = EFFECT_SIZES, B = B_REPS,
                         mc.cores = N_CORES, mc.set.seed = TRUE)
    df_sub <- do.call(rbind, res_list)
    saveRDS(df_sub, ckpt_file); all_results[[tag]] <- df_sub
    cat(sprintf("  Completed %s in %.1f sec\n", tag, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
}

final_df <- do.call(rbind, all_results); rownames(final_df) <- NULL
out <- paste0("results_mosaic_paired", OUT_TAG)
saveRDS(final_df, paste0("results/rds/", out, ".rds"))
write.csv(final_df, paste0("results/csv/", out, ".csv"), row.names = FALSE)
cat(sprintf("Saved %s.rds & .csv (%d rows).\n", out, nrow(final_df)))
