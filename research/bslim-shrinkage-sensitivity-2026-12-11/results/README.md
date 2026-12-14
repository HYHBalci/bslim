# B-SLIM half-Cauchy scale sweep

This preliminary importance-weighted analysis preceded the [complete MCMC refits at every scale](../full-refit-results/README.md). Use the full-refit report for the completed experiment.

Across the 350 paired trials, changing the scale has a modest average effect on the posteriors, with larger changes in some rare-subgroup trials. Increasing the scale from 1 to 8 changes a CATE posterior mean by 0.048 outcome units on average, or 0.158 baseline posterior SD, and increases mean profile-wise interval width by 7.3%. The largest single-profile mean change is 0.575 outcome units, or 0.693 posterior SD, in rare-benefit trial 7138. That trial receives an additional native validation fit at scale 8.

The directional FDR depends on the scenario and remains well above 5% in exact-zero and rare-benefit scenarios throughout the scale grid under the specified declaration rule. These FDR estimates concern declarations on the full reporting grid. The original top-20 interval coverage comparison is reported separately below.

| Scale | Mean absolute CATE mean change | Change / baseline posterior SD | Mean width change | Profiles changing declaration |
| ---: | ---: | ---: | ---: | ---: |
| 0.5 | 0.024 | 0.081 | -4.3% | 2.0% |
| 1 | 0.000 | 0.000 | +0.0% | 0.0% |
| 2 | 0.021 | 0.069 | +3.3% | 1.6% |
| 4 | 0.037 | 0.121 | +5.7% | 2.7% |
| 8 | 0.048 | 0.158 | +7.3% | 3.5% |

Averages give equal weight to trials and equal weight to grid profiles within a trial.

## Design and calculation

The comparison uses all 350 issue #5 trials, with 400 patients per trial and 50 trials per scenario. The half-Cauchy scale on treatment slopes is 0.5, 1, 2, 4 or 8. The baseline uses two slopes, with a third slope in rare-subgroup scenarios. The archived joint posterior banks contain four chains with 1,000 or 2,000 retained draws per chain, all passing the recorded convergence checks.

Each alternative posterior is computed from the archived draws using the exact coefficient-prior density ratio after analytically integrating out every local scale. This preserves the full model’s posterior dependence on residual variance and the prognostic forest. The induced prior for CATE minus ATE has its widths multiplied by the half-Cauchy scale. The table measures how much the *posterior* changes.

For $q=\beta_j^2/(2\sigma^2)$, the marginal coefficient density is proportional to $\exp(q/a^2)E_1(q/a^2)/(a\sigma)$. Multiply its ratio to the scale-1 density over slopes to obtain a draw’s weight. Numerical quadrature independently checked this identity. Weighted quantiles use cumulative weight centers rescaled to the sample endpoints, agreeing with ordinary type-7 quantiles at equal weights.

Intervals are 95% equal-tailed intervals. Top-20 and bottom-20 nominations are frozen from scale 1. For FDR, each profile receives the direction with greater posterior sign probability. Declare the largest prefix of profiles with average posterior sign-error probability at most 5%. An erroneous direction or a declaration at a true zero counts as false. Trials with zero discoveries contribute zero FDP. Distinct grid profiles receive equal weight in the primary FDR. The CSVs also include population-weighted FDR and FDR for declaring a sign when its 95% interval excludes zero.

## Posterior and interval sensitivity

Changes are relative to scale 1 on identical trials and profiles. CATE changes average absolute changes in posterior means. Width changes average profile-wise proportional changes across the grid.

| Scenario | Scale | CATE mean change | Change / baseline posterior SD | Interval endpoint change | Width change |
| --- | ---: | ---: | ---: | ---: | ---: |
| Smooth 0.60 | 0.5 | 0.0133 | 0.058 | 0.0185 | -2.2% |
| Smooth 0.60 | 2 | 0.0109 | 0.046 | 0.0150 | +1.9% |
| Smooth 0.60 | 4 | 0.0189 | 0.080 | 0.0260 | +3.3% |
| Smooth 0.60 | 8 | 0.0244 | 0.103 | 0.0335 | +4.2% |
| Smooth 1.00 | 0.5 | 0.0131 | 0.057 | 0.0196 | -2.4% |
| Smooth 1.00 | 2 | 0.0108 | 0.045 | 0.0160 | +2.1% |
| Smooth 1.00 | 4 | 0.0186 | 0.078 | 0.0276 | +3.6% |
| Smooth 1.00 | 8 | 0.0241 | 0.100 | 0.0356 | +4.6% |
| Weak 0.05 | 0.5 | 0.0209 | 0.091 | 0.0353 | -7.2% |
| Weak 0.05 | 2 | 0.0179 | 0.077 | 0.0263 | +5.2% |
| Weak 0.05 | 4 | 0.0315 | 0.136 | 0.0447 | +8.8% |
| Weak 0.05 | 8 | 0.0414 | 0.178 | 0.0569 | +11.1% |
| Weak 0.22 | 0.5 | 0.0200 | 0.088 | 0.0359 | -7.3% |
| Weak 0.22 | 2 | 0.0172 | 0.075 | 0.0272 | +5.5% |
| Weak 0.22 | 4 | 0.0304 | 0.132 | 0.0461 | +9.2% |
| Weak 0.22 | 8 | 0.0401 | 0.175 | 0.0592 | +11.8% |
| Rare benefit | 0.5 | 0.0494 | 0.117 | 0.0569 | -3.0% |
| Rare benefit | 2 | 0.0425 | 0.100 | 0.0479 | +2.4% |
| Rare benefit | 4 | 0.0742 | 0.175 | 0.0828 | +4.2% |
| Rare benefit | 8 | 0.0960 | 0.227 | 0.1067 | +5.6% |
| Rare harm | 0.5 | 0.0309 | 0.074 | 0.0361 | -0.5% |
| Rare harm | 2 | 0.0300 | 0.069 | 0.0328 | +0.7% |
| Rare harm | 4 | 0.0540 | 0.123 | 0.0586 | +1.3% |
| Rare harm | 8 | 0.0708 | 0.160 | 0.0765 | +1.8% |
| Exact zero | 0.5 | 0.0192 | 0.084 | 0.0365 | -7.4% |
| Exact zero | 2 | 0.0163 | 0.071 | 0.0277 | +5.5% |
| Exact zero | 4 | 0.0287 | 0.124 | 0.0468 | +9.3% |
| Exact zero | 8 | 0.0378 | 0.164 | 0.0601 | +11.9% |

## Directional FDR and discoveries

Cells show empirical directional FDR and mean number of declarations per trial. Each scenario contains 50 independent trials, so the scale comparison has limited precision for small FDR differences.

| Scenario | Scale 0.5 | Scale 1 | Scale 2 | Scale 4 | Scale 8 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Smooth 0.60 | 4.7% / 91.7 | 4.9% / 90.9 | 5.0% / 90.3 | 5.1% / 89.7 | 5.3% / 89.5 |
| Smooth 1.00 | 0.4% / 99.6 | 0.4% / 99.5 | 0.5% / 99.5 | 0.6% / 99.4 | 0.6% / 99.3 |
| Weak 0.05 | 6.5% / 10.2 | 8.7% / 11.1 | 8.5% / 11.8 | 8.5% / 12.4 | 11.4% / 13.0 |
| Weak 0.22 | 0.3% / 55.3 | 0.6% / 51.9 | 0.8% / 49.7 | 1.1% / 48.4 | 1.6% / 48.0 |
| Rare benefit | 28.1% / 138.3 | 29.3% / 140.9 | 30.3% / 143.7 | 31.4% / 145.8 | 31.9% / 147.2 |
| Rare harm | 1.8% / 185.7 | 1.5% / 187.5 | 1.4% / 188.8 | 1.3% / 189.7 | 1.3% / 190.2 |
| Exact zero | 22.0% / 6.0 | 28.0% / 7.5 | 28.0% / 8.7 | 28.0% / 9.3 | 28.0% / 9.7 |

Paired differences in FDR from scale 1, with 95% Monte Carlo intervals from 10,000 whole-trial bootstrap resamples within each scenario, are shown below in percentage points.

| Scenario | Scale 0.5 | Scale 2 | Scale 4 | Scale 8 |
| --- | ---: | ---: | ---: | ---: |
| Smooth 0.60 | -0.14 [-0.47, +0.18] | +0.14 [-0.07, +0.37] | +0.29 [-0.04, +0.66] | +0.48 [+0.08, +0.94] |
| Smooth 1.00 | -0.04 [-0.13, +0.00] | +0.11 [+0.02, +0.22] | +0.15 [+0.02, +0.30] | +0.19 [+0.02, +0.41] |
| Weak 0.05 | -2.15 [-6.55, +0.42] | -0.17 [-1.16, +0.46] | -0.23 [-1.47, +0.64] | +2.71 [-0.86, +7.94] |
| Weak 0.22 | -0.26 [-0.78, +0.00] | +0.24 [+0.00, +0.67] | +0.58 [+0.09, +1.34] | +1.04 [+0.25, +2.14] |
| Rare benefit | -1.21 [-2.00, -0.53] | +0.96 [+0.52, +1.50] | +2.08 [+1.10, +3.30] | +2.54 [+1.34, +4.01] |
| Rare harm | +0.22 [-0.10, +0.68] | -0.12 [-0.43, +0.11] | -0.23 [-0.76, +0.15] | -0.24 [-0.88, +0.22] |
| Exact zero | -6.00 [-14.00, +0.00] | +0.00 [+0.00, +0.00] | +0.00 [+0.00, +0.00] | +0.00 [+0.00, +0.00] |

## Coverage and width on the frozen top 20

Cells show FCR and mean interval width. The accompanying CSVs also report the frozen bottom 20 and every rare-subgroup profile. The archived top 20 contain zero rare-harm profiles.

| Scenario | Scale 0.5 | Scale 1 | Scale 2 | Scale 4 | Scale 8 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Smooth 0.60 | 8.2% / 0.943 | 8.7% / 0.961 | 9.2% / 0.978 | 9.4% / 0.991 | 9.5% / 0.999 |
| Smooth 1.00 | 3.6% / 0.954 | 3.6% / 0.975 | 4.0% / 0.993 | 4.9% / 1.006 | 4.9% / 1.016 |
| Weak 0.05 | 3.9% / 0.865 | 4.5% / 0.954 | 5.3% / 1.018 | 6.0% / 1.060 | 6.1% / 1.087 |
| Weak 0.22 | 1.2% / 0.865 | 1.9% / 0.959 | 2.2% / 1.027 | 2.4% / 1.074 | 2.5% / 1.106 |
| Rare benefit | 5.4% / 2.183 | 3.7% / 2.179 | 2.8% / 2.182 | 2.1% / 2.189 | 2.0% / 2.197 |
| Rare harm | 5.0% / 0.970 | 5.4% / 0.990 | 7.0% / 1.007 | 7.7% / 1.019 | 8.3% / 1.028 |
| Exact zero | 0.6% / 0.860 | 1.8% / 0.950 | 2.9% / 1.017 | 3.1% / 1.062 | 3.4% / 1.093 |

## Numerical validation

Scale 1 reproduced the archived coefficient draws exactly in trial 7001. The scorer reproduced the archived interval endpoints with maximum discrepancy 0. The minimum importance-weight ESS over all trial/scale combinations was 2429; the largest normalized weight was 0.0024. This ESS measures weight concentration, with serial dependence assessed separately through the original chain diagnostics and batch means.

Fresh native fits covered the first trial in every scenario at all four alternative scales, plus trial 7138 at scale 8, which has both the lowest weight ESS and the largest posterior mean change. Each fit used four chains with 2,000 retained draws. A research wrapper reparameterizes $\beta=a b$, $\lambda=a L$ within the native treatment transition and transforms its output back. The forest receives the original covariates. The residual variance update uses the transformed coefficients and local scales, preserving its conditional distribution.

All 29 reference fits passed Rhat < 1.01 and bulk/tail ESS > 400. Across these comparisons, the largest discrepancy in a posterior mean was 0.0452 outcome units, or at most 0.070 posterior SD. Full comparisons are in [native-validation.csv](native-validation.csv). Bootstrap intervals condition on the archived posterior banks. The native comparisons and batch-mean errors assess Monte Carlo variation in those posterior calculations separately.

## Files and reproduction

- [Comparison figure](scale-sweep.png) and [vector PDF](scale-sweep.pdf)
- [Scenario results](scenario-results.csv), [paired differences](paired-differences.csv) and [trial-level metrics](trial-metrics.csv)
- [Profile posterior summaries](profile-posteriors.csv.gz) and [calculation checks](verification.json)

Run `run_sweep.py`, then `summarize_sweep.py`, with NumPy, SciPy and Matplotlib available. The scripts use the original checkpoints in `tmp/mark-eb-issue-5`. Run `validate_native.R` with comma-separated trial IDs, scales and a retained-draw count to reproduce native comparisons. The pinned native installation and source checkout are also required for those reference fits.
