# ADEMP-PreReg Simulation Protocol: Large-Sample Location Tests

## 1. Aims (A)
Evaluate Type I error control, statistical power, and Cavus et al. (2021) **Penalized Power ($\pi$)** of classical and robust two-sample location tests across a comprehensive **SEPD Mosaic** of distributions under small to massive sample sizes.

## 2. Data-Generating Mechanisms (D)
- **Distribution Family:** Standardized Skewed Exponential Power Distribution $\text{SEPD}(\mu=0, \sigma=1, \alpha, p)$ following Sánchez-Espigares et al. (2018).
- **Mosaic Grid:** $25 \times 25 = 625$ distributions ($\alpha \in [0.05, 0.95]$, $p \in [1, 50]$, with $\mathcal{N}(0,1)$ at center cell $(13,13)$).
- **Sample Sizes ($n$ per group):** $\{30, 100, 500, 5000, 50000\}$.
- **Effect Sizes ($\delta$):** $\{0.00, 0.03, 0.05, 0.20, 0.50\}$.
- **Replications:** $B = 1000$ per cell ($\text{MCSE} \le 0.0069$ at $\alpha = 0.05$).

## 3. Estimands (E)
- Location shift $\Delta = \mu_1 - \mu_2$ (means and 20% trimmed means).

## 4. Methods (M)
1. Student's $t$-test (`student`)
2. Welch's $t$-test (`welch`)
3. Günver et al. (2026) Log-Adjusted $t$-test (`gunver_log_t`)
4. Yuen's 20% Trimmed-Mean $t$-test (`yuen`)
5. Log-Adjusted Yuen test (`log_yuen`)
6. Wilcoxon / Mann-Whitney test (`wilcoxon`)

## 5. Performance Measures (P)
- Empirical Type I error rate ($\alpha_{\text{emp}}$ at $\delta = 0$)
- Empirical rejection rate / power ($1 - \beta$ at $\delta > 0$)
- Cavus et al. (2021) Penalized Power: $\pi = \frac{1 - \beta}{\sqrt{1 + |1 - \alpha_i / \alpha_0|}}$

## 6. Reproducibility & Storage
- **RNG:** `RNGkind("L'Ecuyer-CMRG")` with `set.seed(2026)` and `mc.set.seed = TRUE`.
- **Checkpoints:** Saved per sample size in `checkpoints/res_full_n<n>.rds`.
- **Final Outputs:** `results_mosaic_full.rds`, `results_mosaic_full.csv`, and `simulation_metadata_full.txt`.
