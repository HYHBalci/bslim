# Simulation scenarios and complete-refit results

Each scenario has 50 independent trials with 400 patients. Every dataset was fitted at half-Cauchy scales 0.5, 1, 2, 4 and 8, giving 1,750 complete B-SLIM fits.

The common outcome model is $Y=0.4X_1-0.3X_2+(A-0.5)\tau(X)+\varepsilon$, with independent $A\sim\operatorname{Bernoulli}(0.5)$ and $\varepsilon\sim N(0,1)$.

| Scenario | True CATE | Population ATE | Purpose |
| --- | --- | ---: | --- |
| Smooth 0.60 | $0.60+0.45x_1+0.35x_2$ | 0.60 | Linear heterogeneity crossing zero |
| Smooth 1.00 | $1.00+0.45x_1+0.35x_2$ | 1.00 | Positive linear heterogeneity |
| Weak 0.05 | $0.05$ | 0.05 | Constant small positive effect |
| Weak 0.22 | $0.22$ | 0.22 | Constant positive effect |
| Rare benefit | $1.80C$ | 0.09 | Zero common-group effect and rare benefit |
| Rare harm | $1.00+0.45x_1+0.35x_2-2.00C$ | 0.90 | Positive common-group effects and rare harm |
| Exact zero | $0$ | 0.00 | Global null |

The covariates have mean zero. In 80% of patients, X2 is X1 plus Gaussian noise with SD 0.1, clipped to [-1,1]. Otherwise X2 is independently uniform on [-1,1]. X1 is uniform on [-1,1]. The rare-group indicator is independent Bernoulli(0.05).

## Coverage of 95% credible intervals

The same original top-20 nominations are assessed at every scale. Cells give percent coverage with trial-level Monte Carlo SE in parentheses.

| Scenario | 0.5 | 1 | 2 | 4 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Smooth 0.60 | 91.8 (3.0) | 91.3 (3.0) | 90.7 (3.1) | 90.4 (3.2) | 90.7 (3.2) |
| Smooth 1.00 | 96.5 (1.8) | 96.4 (1.8) | 95.6 (1.8) | 95.9 (1.8) | 95.2 (2.1) |
| Weak 0.05 | 96.3 (2.1) | 95.5 (2.4) | 94.8 (2.6) | 94.3 (2.7) | 94.1 (2.8) |
| Weak 0.22 | 98.9 (0.9) | 98.3 (1.4) | 97.7 (1.7) | 97.7 (1.9) | 97.5 (2.0) |
| Rare benefit | 94.8 (2.9) | 96.3 (2.6) | 97.5 (2.1) | 98.0 (2.0) | 98.0 (2.0) |
| Rare harm | 95.9 (1.8) | 94.6 (2.0) | 94.1 (2.1) | 93.1 (2.4) | 92.7 (2.4) |
| Exact zero | 99.5 (0.5) | 98.2 (1.2) | 97.2 (1.9) | 96.8 (2.1) | 96.6 (2.2) |

## Directional FDR

The decision rule declares the largest prefix with mean posterior sign-error probability at most 5% on the full reporting grid. The empirical FDR averages trial FDPs, with zero contribution from trials without declarations. Cells give percent FDR with trial-level MCSE.

| Scenario | 0.5 | 1 | 2 | 4 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Smooth 0.60 | 4.7 (0.6) | 4.9 (0.6) | 5.0 (0.7) | 5.1 (0.8) | 5.5 (0.8) |
| Smooth 1.00 | 0.4 (0.2) | 0.4 (0.2) | 0.5 (0.2) | 0.6 (0.3) | 0.6 (0.3) |
| Weak 0.05 | 6.5 (3.1) | 8.7 (3.5) | 8.6 (3.4) | 9.2 (3.4) | 11.4 (3.8) |
| Weak 0.22 | 0.4 (0.4) | 0.6 (0.6) | 0.8 (0.6) | 1.2 (0.7) | 1.6 (0.8) |
| Rare benefit | 28.1 (1.7) | 29.3 (1.6) | 30.3 (1.6) | 31.3 (1.5) | 31.8 (1.5) |
| Rare harm | 1.8 (1.1) | 1.5 (0.9) | 1.4 (0.7) | 1.3 (0.7) | 1.3 (0.6) |
| Exact zero | 22.0 (5.9) | 28.0 (6.4) | 26.0 (6.3) | 28.0 (6.4) | 28.0 (6.4) |

## Rare-group coverage

These results use all C=1 reporting profiles. The original top-20 rare-harm lists contain zero C=1 profiles.

| Scenario | 0.5 | 1 | 2 | 4 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Rare benefit | 92.4 (3.5) | 93.9 (3.0) | 94.9 (2.6) | 95.6 (2.3) | 95.9 (2.2) |
| Rare harm | 93.1 (3.1) | 93.1 (2.9) | 93.1 (2.6) | 92.7 (2.7) | 92.5 (2.8) |

Reporting grids have 100 profiles, or 200 when evaluated at both levels of C. Primary FDR gives each reporting profile equal weight. The continuous reporting grid is rectangular and includes profiles away from the high-density diagonal of the covariate distribution.

The LaTeX report contains the complete data-generating process, model priors, MCMC configuration, decision rules and paired bootstrap intervals. The figure shows the true CATE surfaces on a shared color scale.
