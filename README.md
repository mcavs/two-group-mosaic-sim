# two-group-mosaic-sim

Monte Carlo simulation study comparing two-group tests (Student t, Welch t,
Günver log-adjusted t, Yuen, log-adjusted Yuen, Wilcoxon; and their paired
counterparts) across a 25×25 mosaic of SEPD distributions (skewness α ∈ [0, 1],
kurtosis p ∈ [1, 50]), following the ADEMP framework.

## Experiments

| # | Design | Sample sizes | Simulation | Figures |
|---|---|---|---|---|
| 1 | Balanced, equal variances | n = 15, 30, 100, 500, 5 000, 50 000 | `R/03_run_ademp_mosaic_sim.R` | `R/05_generate_mosaic_report.R` |
| 2 | Unbalanced (1:2, 1:3, 1:4), equal variances | n = 15, 30, 100, 500, 5 000 (total N = 2n) | `R/08_run_unbalanced_sim.R` | `R/10_plot_unbalanced_mosaic.R` |
| 3 | Unbalanced × heterogeneous variances (1:2, 1:3, 1:4; direct / inverse) | n = 15, 30, 100, 500, 5 000 (total N = 2n) | `R/09_run_unbalanced_hetero_sim.R` | `R/11_plot_unbalanced_hetero_mosaic.R` |
| 4 | Paired samples, Gaussian copula (ρ = 0.2, 0.5, 0.8) | n = 15, 30, 100, 500, 5 000 | `R/12_run_paired_sim.R` | `R/13_plot_paired_mosaic.R` |
| 5 | Validation checks | n = 30 (B = 10 000); n₁ = 20, n₂ = 80, sd 1:3 | `R/06_test_b10000_n30.R`, `R/07_test_unbalanced_hetero.R` | (same scripts) |

Effect sizes d = 0, 0.03, 0.05, 0.20, 0.50; B = 1 000 replications per cell.

## Layout

```
R/                 simulation and plotting code
  01_sepd_mosaic.R        SEPD generator (rsepd, qsepd) and mosaic grid
  02_tests_and_metrics.R  test implementations and penalized power
  04_plot_mosaic.R        shared plotting helpers
results/
  csv/             full results as CSV (hetero file gzipped: >100 MB uncompressed)
  rds/             the same results as compact R objects (used by plot scripts)
figures/
  01_balanced/           type1_error/ power/ penalized_power/
  02_unbalanced/         type1_error/ power/ penalized_power/
  03_unbalanced_hetero/  type1_error/ power/<n ratio>/ penalized_power/<n ratio>/
  04_paired/             type1_error/ power/ penalized_power/
  05_validation/
docs/              experiment status log and ADEMP notes
```

## Running

Run every script from the repository root, e.g.

```sh
Rscript R/03_run_ademp_mosaic_sim.R
Rscript R/05_generate_mosaic_report.R
```

Simulations save one checkpoint per condition in `checkpoints*/` (not tracked) and
skip conditions whose checkpoint already exists. Set `RUN_N` (comma list) to
compute only selected sample sizes, e.g. `RUN_N=15 Rscript R/12_run_paired_sim.R`.

Reading results:

```r
df <- readRDS("results/rds/results_mosaic_full.rds")
het <- read.csv("results/csv/results_mosaic_unbalanced_hetero.csv.gz")
```
