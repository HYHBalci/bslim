# Full B-SLIM refits across half-Cauchy scales

> Status update, 14 December 2026. These are genuine MCMC refits of the earlier seven custom scenarios. The FDR table below measures directional sign errors on a reporting grid. The revised patient-threshold experiment using the paper's scenarios is specified in the [reorganization plan](../../bslim-paper-scale-sweep-2026-12-14/README.md). This report is retained as exploratory evidence.

All 350 original datasets were fitted from fresh initial states at each of five scales, giving 1,750 complete B-SLIM fits. Each dataset contains 400 randomized patients. The half-Cauchy slope scales are 0.5, 1, 2, 4 and 8. Every fit updates the prognostic forest, treatment coefficients, local scales and residual variance through MCMC.

The research C++ kernel introduces `local_prior_scale` in the half-Cauchy auxiliary update. Its inverse-gamma rate is `1 / local_prior_scale^2 + 1 / lambda_j^2`. The R fitting driver passes that value into every treatment update. Posterior means, probabilities and quantiles below use ordinary averages and quantiles of the fresh chains.

Each fit uses four chains and 500 burn-in iterations. The final banks have 1,000 retained draws per chain in 1,618 fits, 2,000 in 128 fits and 4,000 in four fits. Certification checks rank-normalized and folded split Rhat < 1.01 and bulk/tail ESS > 400 for coefficients and the CATE contrasts on the reporting profiles. Diagnostics on log local scales and log residual variance are also saved. The native source pin is `5ea43eeffcbd8efc387eb485b71f88f854be5e59`.

The local-scale/residual-variance diagnostic maximum Rhat is 1.040. 895 fits have a nuisance Rhat above 1.01. These nuisance diagnostics are reported separately from the coefficient/CATE stopping rule. Longer runs completed during the local-scale checks are retained in the final analysis.

## Average posterior changes from scale 1

Averages give equal weight to trials and equal weight to reporting profiles within a trial.

| Scale | Absolute CATE mean change | Change / baseline posterior SD | Interval endpoint change | Width change |
| ---: | ---: | ---: | ---: | ---: |
| 0.5 | 0.0243 | 0.083 | 0.0353 | -4.2% |
| 1 | 0.0000 | 0.000 | 0.0000 | +0.0% |
| 2 | 0.0212 | 0.070 | 0.0289 | +3.4% |
| 4 | 0.0369 | 0.122 | 0.0488 | +5.8% |
| 8 | 0.0481 | 0.159 | 0.0626 | +7.5% |

## Coverage of 95% intervals on the same top 20

The original scale-1 top-20 nomination identities are frozen across all scales. Values are 100% minus trial-averaged FCR.

| Scenario | Scale 0.5 | Scale 1 | Scale 2 | Scale 4 | Scale 8 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Smooth 0.60 | 91.8% | 91.3% | 90.7% | 90.4% | 90.7% |
| Smooth 1.00 | 96.5% | 96.4% | 95.6% | 95.9% | 95.2% |
| Weak 0.05 | 96.3% | 95.5% | 94.8% | 94.3% | 94.1% |
| Weak 0.22 | 98.9% | 98.3% | 97.7% | 97.7% | 97.5% |
| Rare benefit | 94.8% | 96.3% | 97.5% | 98.0% | 98.0% |
| Rare harm | 95.9% | 94.6% | 94.1% | 93.1% | 92.7% |
| Exact zero | 99.5% | 98.2% | 97.2% | 96.8% | 96.6% |

## Directional FDR on the full reporting grid

Choose each profile's more probable sign and declare the largest prefix with mean posterior sign-error probability at most 5%. A wrong sign or a declaration at a true zero counts as false. Trials with zero declarations contribute zero FDP.

| Scenario | Scale 0.5 | Scale 1 | Scale 2 | Scale 4 | Scale 8 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Smooth 0.60 | 4.7% | 4.9% | 5.0% | 5.1% | 5.5% |
| Smooth 1.00 | 0.4% | 0.4% | 0.5% | 0.6% | 0.6% |
| Weak 0.05 | 6.5% | 8.7% | 8.6% | 9.2% | 11.4% |
| Weak 0.22 | 0.4% | 0.6% | 0.8% | 1.2% | 1.6% |
| Rare benefit | 28.1% | 29.3% | 30.3% | 31.3% | 31.8% |
| Rare harm | 1.8% | 1.5% | 1.4% | 1.3% | 1.3% |
| Exact zero | 22.0% | 28.0% | 26.0% | 28.0% | 28.0% |

## Mean interval width on the same top 20

Widths are in the simulated outcome units.

| Scenario | Scale 0.5 | Scale 1 | Scale 2 | Scale 4 | Scale 8 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Smooth 0.60 | 0.945 | 0.961 | 0.979 | 0.992 | 1.001 |
| Smooth 1.00 | 0.953 | 0.974 | 0.993 | 1.007 | 1.017 |
| Weak 0.05 | 0.863 | 0.954 | 1.020 | 1.063 | 1.091 |
| Weak 0.22 | 0.863 | 0.959 | 1.031 | 1.079 | 1.111 |
| Rare benefit | 2.185 | 2.179 | 2.183 | 2.187 | 2.197 |
| Rare harm | 0.970 | 0.990 | 1.010 | 1.021 | 1.031 |
| Exact zero | 0.859 | 0.950 | 1.017 | 1.063 | 1.096 |

The rare-harm top-20 list contains zero rare-harm profiles. The CSVs therefore also include coverage, width and detection rates on all rare profiles and on the frozen bottom 20. The primary FDR counts distinct reporting profiles equally. Population-weighted FDR and the FDR of declaring a sign whenever a 95% interval excludes zero are saved separately.

Each scenario has 50 independent trials. Paired 95% Monte Carlo intervals use 10,000 whole-trial bootstrap resamples within scenario. They condition on the simulated posterior calculations, whose MCMC diagnostics and batch-mean standard errors are saved separately.

## Output and reproduction

- [Figure](full-refit-sweep.png) and [vector PDF](full-refit-sweep.pdf)
- [Example posterior densities](posterior-examples.png) and [vector PDF](posterior-examples.pdf). The fixed profiles have x1=x2=1 and C=1 in the rare-benefit example. Dotted lines show true CATEs.
- [Scenario results](scenario-results.csv), [paired differences](paired-differences.csv) and [every trial/scale result](trial-metrics.csv)
- [Profile posterior summaries](profile-posteriors.csv.gz) and [verification](verification.json)

Run `build_native_scale.R` once, then `run_full_refits.py` and `score_full_refits.py`. The fit driver resumes from completed checkpoints in `tmp/bslim-full-scale-refits-20261211`. It regenerates each original dataset using the archived seed and checks its design and truth against the archive. The scale-1 draws are compared with the archived draws along each chain's shared prefix. All 350 baseline prefix comparisons agree to within 1e-12, including fits whose chains were extended.
