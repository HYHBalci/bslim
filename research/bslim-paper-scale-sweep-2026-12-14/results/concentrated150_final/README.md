# B-SLIM Concentrated 50-Replicate Scale Sweep — Results & Mechanistic Analysis

Date: 15 December 2026  
Branch: `bslim-paper-scale-sweep-2026-12-14`  
Tracking issue: [HYHBalci/bcf-linear#6](https://github.com/HYHBalci/bcf-linear/issues/6)

---

## 1. Executive Summary

We completed all **450 / 450 fits (0 failures)** for the concentrated paper-scenario study: **50 independent datasets per cell** across the three highest-leverage $\mu_{\text{nonlin}}$ scenarios from the submitted *Statistics in Medicine* manuscript (`methodology-8.3.8.tex`, $n = 500$, 250 BART trees, 14 continuous/binary interactions, pairwise-interaction `arm::bayesglm` propensity, 4 chains × 2,000 retained draws = 8,000 pooled draws) at bracketing half-Cauchy local scales $a \in \{0.5, 1, 8\}$.

**Headline mechanistic finding:** Nearly **100% of the prior-scale sensitivity** in B-SLIM comes from the **6 main effects**, not the 14 interactions. Because `hc-hs` places an adaptive global scale $\lambda_{\text{glob}} \sim \mathcal{C}^+(0, 1)$ on the interaction block, $\lambda_{\text{glob}}$ automatically rescales as $\propto 1/a$ across the 16× sweep ($a \times \mathrm{Med}(\lambda_{\text{glob}})$ stays constant), leaving all 14 interaction slopes (both true $\beta_{2,4}=2$ and the 13–14 null interactions) virtually invariant to $a$. By contrast, the 6 main effects have **no global shrinkage parameter** in `hc-hs`, so widening $a: 0.5 \to 1 \to 8$ inflates null main-effect $\ell_2$ noise by **+34% to +36%** across all scenarios.

1. **Paradoxical interval degradation as $a$ increases:** Across all three scenarios, moving $a: 0.5 \to 1 \to 8$ makes 95% CIs simultaneously **wider AND worse-covered**, because null main-effect error grows faster than CI width.
2. **$a = 0.5$ outperforms $a = 1$ in Homogeneous and Linear interaction:** Tighter shrinkage lowers CATE RMSE (`-0.021` / `-0.020`), narrows 95% CIs (`-0.051` / `-0.050`), improves 95% coverage (`+0.46 pp` / `+0.42 pp`), lowers CRPS, cuts Homogeneous mean false declarations (`12.1 → 10.2`) and trial-level FDR (`52% → 48%`), and in Linear interaction simultaneously raises Top-25% sensitivity (`+1.14 pp [+0.69, +1.60]`) while lowering Top-10% FDR (`-0.28 pp [-0.65, -0.02]`).
3. **Shrinkage–sensitivity trade-off in Mild saturation:** Because the weak true slope $\beta_1 \approx 0.38$ lives in the un-globally-shrunk main-effect block, its posterior mean moves `0.344` ($a=0.5$) → `0.358` ($a=1$) → `0.379` ($a=8$). Top-25% FDR stays flat (~4%) while Top-25% sensitivity shifts `7.9% → 8.6% → 10.2%`. At the selective **Top-10% cutoff**, however, noisier null main effects at $a = 8$ **more than double FDR** (`2.7% → 3.2% → 7.4%`; $\Delta(8\text{ vs }1) = +4.20\text{ pp}\ [+0.77, +9.28]$; conditional FDR `7.5% → 7.9% → 15.3%`) and drop Frozen-$a_1$ responder coverage by **$-5.7$ pp** (`83.7% → 78.0%`, vs `87.2%` at $a=0.5$).
4. **Robust to MCMC mixing:** Splitting the 50 trials per cell into the best-mixing half vs worst-mixing half by worst split $\hat{R}$ yields identical directions and magnitudes across RMSE, coverage, and FDR.

---

## 2. Figures

![Scale sensitivity dashboard across 50 replicates/cell](scale_sensitivity_dashboard.png)

![Paired differences vs reference scale a=1 with 95% whole-trial bootstrap CIs](paired_differences.png)

---

## 3. Summary Tables (50 Replicates / Cell, $n = 500$, $\mu_{\text{nonlin}}$)

### 3.1 Estimation, Calibration & Null-Modifier False Positives

| Scenario | Scale $a$ | Trials | CATE RMSE | 95% Cov | 95% Width | CRPS | $\|\Delta\text{mean}\|/\text{SD}$ | Null-Mod FPs | Any Null FP | Mean max $\hat{R}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Homogeneous** ($\tau = 3$) | 0.5 | 50 | 0.296 | 97.9% | 1.429 | 0.167 | 0.078 | 0.10 | 10.0% | 1.029 |
| | 1.0 | 50 | 0.317 | 97.4% | 1.480 | 0.179 | 0.000 | 0.16 | 14.0% | 1.030 |
| | 8.0 | 50 | 0.347 | 96.9% | 1.548 | 0.195 | 0.105 | 0.18 | 16.0% | 1.030 |
| **Linear interaction** ($1+2x_2x_4$) | 0.5 | 50 | 0.353 | 96.7% | 1.589 | 0.195 | 0.072 | 0.12 | 12.0% | 1.023 |
| | 1.0 | 50 | 0.373 | 96.2% | 1.639 | 0.205 | 0.000 | 0.12 | 12.0% | 1.025 |
| | 8.0 | 50 | 0.403 | 95.5% | 1.697 | 0.222 | 0.100 | 0.26 | 24.0% | 1.025 |
| **Mild saturation** (sigmoid $0.4$) | 0.5 | 50 | 0.332 | 96.6% | 1.438 | 0.185 | 0.084 | 0.10 | 8.0% | 1.027 |
| | 1.0 | 50 | 0.346 | 96.3% | 1.479 | 0.193 | 0.000 | 0.12 | 8.0% | 1.028 |
| | 8.0 | 50 | 0.372 | 95.7% | 1.537 | 0.208 | 0.110 | 0.22 | 16.0% | 1.030 |

### 3.2 Patient Discoveries — Top 25% (Primary), Top 10%, and Top 50%

| Scenario | $a$ | T25 Uncond FDR (MCSE) | T25 Cond FDR | T25 Sens | T25 Mean $R$ | T25 Empty | T25 Decl FCR | Frozen-$a_1$ Cov | T10 FDR (Cond) | T10 Sens | T50 FDR (Cond) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Homogeneous** | 0.5 | 48.0% (7.1) | 100% | — | 10.2 | 52.0% | 48.0% | 37.4% | 48.0% (100%) | — | 48.0% (100%) |
| | 1.0 | 52.0% (7.1) | 100% | — | 12.1 | 48.0% | 52.0% | 0.0% | 52.0% (100%) | — | 52.0% (100%) |
| | 8.0 | 60.0% (7.0) | 100% | — | 14.1 | 40.0% | 60.0% | 7.4% | 60.0% (100%) | — | 60.0% (100%) |
| **Linear int.** | 0.5 | 0.3% (0.1) | 0.3% | 58.5% | 73.3 | 0.0% | 4.6% | 95.2% | 0.8% (0.8%) | 43.0% | 0.2% (0.2%) |
| | 1.0 | 0.3% (0.1) | 0.3% | 57.3% | 72.0 | 0.0% | 5.1% | 94.9% | 1.1% (1.1%) | 42.2% | 0.3% (0.3%) |
| | 8.0 | 0.5% (0.2) | 0.5% | 56.0% | 70.4 | 0.0% | 5.9% | 94.3% | 1.5% (1.5%) | 41.7% | 0.3% (0.3%) |
| **Mild sat.** | 0.5 | 4.2% (2.2) | 7.0% | 7.9% | 10.6 | 40.0% | 8.4% | 87.2% | 2.7% (7.5%) | 5.2% | 2.2% (2.7%) |
| | 1.0 | 3.9% (1.5) | 6.2% | 8.6% | 11.8 | 38.0% | 10.1% | 83.7% | 3.2% (7.9%) | 6.0% | 2.2% (2.7%) |
| | 8.0 | 4.0% (1.3) | 5.9% | 10.2% | 14.1 | 32.0% | 12.9% | 78.0% | 7.4% (15.3%) | 7.4% | 2.8% (3.3%) |

### 3.3 Paired Differences vs Reference Scale $a = 1$ (95% Whole-Trial Bootstrap CIs)

| Scenario | Comparison | $\Delta$ T25 FDR (pp) | $\Delta$ T25 Sens (pp) | $\Delta$ T10 FDR (pp) | $\Delta$ 95% Cov (pp) | $\Delta$ Width | $\Delta$ CATE RMSE |
|---|---|---:|---:|---:|---:|---:|---:|
| **Homogeneous** | 0.5 vs 1 | $-4.00$ $[-10.0, 0.0]$ | — | $-4.00$ $[-10.0, 0.0]$ | $+0.46$ $[+0.18, +0.75]$ | $-0.051$ $[-0.056, -0.047]$ | $-0.021$ $[-0.025, -0.017]$ |
| | 8 vs 1 | $+8.00$ $[0.0, +18.0]$ | — | $+8.00$ $[-2.0, +18.0]$ | $-0.56$ $[-0.81, -0.33]$ | $+0.067$ $[+0.062, +0.073]$ | $+0.031$ $[+0.027, +0.035]$ |
| **Linear int.** | 0.5 vs 1 | $-0.08$ $[-0.21, +0.02]$ | $+1.14$ $[+0.69, +1.60]$ | $-0.28$ $[-0.65, -0.02]$ | $+0.42$ $[+0.19, +0.65]$ | $-0.050$ $[-0.055, -0.045]$ | $-0.020$ $[-0.024, -0.016]$ |
| | 8 vs 1 | $+0.18$ $[+0.02, +0.38]$ | $-1.36$ $[-1.76, -0.96]$ | $+0.43$ $[+0.10, +0.84]$ | $-0.70$ $[-0.98, -0.45]$ | $+0.058$ $[+0.053, +0.063]$ | $+0.030$ $[+0.025, +0.035]$ |
| **Mild sat.** | 0.5 vs 1 | $+0.33$ $[-1.05, +2.37]$ | $-0.75$ $[-1.39, -0.21]$ | $-0.47$ $[-1.44, +0.18]$ | $+0.34$ $[-0.02, +0.75]$ | $-0.041$ $[-0.046, -0.037]$ | $-0.014$ $[-0.019, -0.009]$ |
| | 8 vs 1 | $+0.14$ $[-1.15, +1.14]$ | $+1.57$ $[+0.93, +2.27]$ | $+4.20$ $[+0.77, +9.28]$ | $-0.54$ $[-0.91, -0.21]$ | $+0.058$ $[+0.050, +0.066]$ | $+0.027$ $[+0.022, +0.032]$ |

### 3.4 Main-Effect vs Interaction Block Decomposition

| Scenario | Scale $a$ | Null Main $\ell_2$ | Null Main SD | Any Null Main FP | Null Int $\ell_2$ | Null Int SD | Any Null Int FP | Median $\lambda_{\text{glob}}$ | $a \times \text{Med}(\lambda_{\text{glob}})$ | $\hat{\sigma}$ | $\hat{\beta}_1$ | $\hat{\beta}_{2,4}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Homogeneous** | 0.5 | 0.217 | 0.119 | 8.0% | 0.136 | 0.067 | 2.0% | 0.071 | 0.036 | 0.915 | 0.001 | 0.000 |
| | 1.0 | 0.249 | 0.127 | 12.0% | 0.139 | 0.068 | 2.0% | 0.037 | 0.037 | 0.914 | 0.001 | 0.000 |
| | 8.0 | 0.296 | 0.140 | 14.0% | 0.141 | 0.068 | 2.0% | 0.005 | 0.040 | 0.912 | 0.002 | 0.001 |
| **Linear int.** | 0.5 | 0.229 | 0.120 | 8.0% | 0.217 | 0.088 | 4.0% | 0.180 | 0.090 | 0.910 | 0.030 | 1.999 |
| | 1.0 | 0.259 | 0.129 | 8.0% | 0.222 | 0.090 | 4.0% | 0.094 | 0.094 | 0.909 | 0.034 | 2.000 |
| | 8.0 | 0.308 | 0.140 | 20.0% | 0.223 | 0.090 | 4.0% | 0.012 | 0.096 | 0.907 | 0.041 | 2.000 |
| **Mild sat.** | 0.5 | 0.221 | 0.123 | 6.0% | 0.122 | 0.063 | 2.0% | 0.064 | 0.032 | 0.904 | 0.344 | 0.002 |
| | 1.0 | 0.252 | 0.132 | 8.0% | 0.126 | 0.064 | 2.0% | 0.033 | 0.033 | 0.903 | 0.358 | 0.003 |
| | 8.0 | 0.298 | 0.145 | 16.0% | 0.129 | 0.064 | 2.0% | 0.004 | 0.032 | 0.899 | 0.379 | 0.003 |

## 4. Files

- [trial_metrics.csv](trial_metrics.csv) — per-trial, per-scale estimation, calibration, discovery, and convergence metrics (450 rows)
- [scenario_summary.csv](scenario_summary.csv) — cell × scale means and Monte Carlo SEs
- [paired_differences.csv](paired_differences.csv) — paired differences vs scale 1 with 10,000-resample whole-trial bootstrap 95% CIs
- [block_decomposition_trials.csv](block_decomposition_trials.csv) — main-effect vs interaction block decomposition per fit
- [summary.md](summary.md) — auto-generated scoring report
- [scale_sensitivity_dashboard.png](scale_sensitivity_dashboard.png) / [scale_sensitivity_dashboard.pdf](scale_sensitivity_dashboard.pdf)
- [paired_differences.png](paired_differences.png) / [paired_differences.pdf](paired_differences.pdf)
