# Mark's update with the projected spike-and-slab prior

## Check against the sketch

The replacement prior combines an exact zero spike with a centered Gaussian slab with variance `s² k_i`. The treatment intercept is included in the replacement block. The participant-standardized design gives `k_i = 1 + sum of squared standardized covariates` for the isotropic slab. Both mixture parameters are learned in each trial by Mark's update, sample, and maximum-likelihood refit loop. The constant-width comparator uses the same two-component family and the same bounds on `s`, with `k_i = 1`.

The independent native verification differed by at most 0.000577 outcome units for the fixed-prior endpoints and 0.0000029 in posterior atom probability.

## FCR and width on the same nominations

The comparison used 350 of 350 archived trials, with 20 identical nominations per trial. Cells show observed FCR / mean interval width. FCR averages the fraction of reported intervals missing the true CATE across trials.

| Scenario | Ordinary B-SLIM | Projected slab | Constant slab | Earlier continuous EB | Earlier exact-zero EB | Full-grid tolerance |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Smooth 0.60 | 8.7% / 0.961 | 5.8% / 0.927 | 7.8% / 0.896 | 18.1% / 0.723 | 18.1% / 0.725 | 1.4% / 1.201 |
| Smooth 1.00 | 3.6% / 0.975 | 2.6% / 0.958 | 2.7% / 0.943 | 19.3% / 0.740 | 19.4% / 0.740 | 0.1% / 1.219 |
| Weak 0.05 | 4.5% / 0.954 | 90.5% / 0.078 | 82.0% / 0.100 | 58.5% / 0.116 | 66.0% / 0.098 | 0.1% / 1.223 |
| Weak 0.22 | 1.9% / 0.959 | 35.7% / 0.487 | 22.0% / 0.479 | 56.0% / 0.102 | 56.0% / 0.101 | 0.0% / 1.235 |
| Rare benefit | 3.7% / 2.179 | 33.4% / 1.691 | 80.3% / 0.699 | 76.1% / 0.772 | 81.5% / 0.754 | 0.0% / 2.719 |
| Rare harm | 5.4% / 0.990 | 3.2% / 0.971 | 2.1% / 0.955 | 16.5% / 0.760 | 16.6% / 0.759 | 0.0% / 1.240 |
| Exact zero | 1.8% / 0.950 | 0.0% / 0.038 | 0.0% / 0.057 | 56.0% / 0.104 | 54.0% / 0.084 | 0.0% / 1.225 |

## Effect of the projection

In rare-benefit trials, median within-trial `k_i` was 23.17 for rare participants and 2.65 for the other participants.
The projected slab changed rare-benefit FCR by -46.9 percentage points relative to the constant slab (95% trial-bootstrap interval -60.8 to -32.9) and mean width by +0.991. Across their paired rare-benefit reports it rescued 470 misses and introduced 1.
The rare-harm scenario had 0 nominations from its rare stratum.
In the weak 0.05 scenario, 891 of the projected intervals were `[0, 0]`. Each of those intervals missed the true effect.

## Fit diagnostics

- Projected slab reached the cap in 0 trials, had 0 numerical failures, used the slab SD floor in 115 identified fits, and estimated an all-spike prior in 67 trials.
- Constant slab reached the cap in 0 trials, had 0 numerical failures, used the slab SD floor in 116 identified fits, and estimated an all-spike prior in 48 trials.

The 256-draw finer-grid check covered 14 refits. The largest fixed-prior endpoint shift was 0.0003, the largest refitted shift was 0.8323, and 0 of 280 assessed coverage outcomes changed.

The 256-draw repeat on the primary grid includes every trial. The cells show FCR / mean width for the higher-draw refits.

| Scenario | Projected slab | Constant slab |
| --- | ---: | ---: |
| Smooth 0.60 | 5.8% / 0.927 | 7.8% / 0.896 |
| Smooth 1.00 | 2.6% / 0.958 | 2.7% / 0.943 |
| Weak 0.05 | 89.8% / 0.080 | 82.0% / 0.100 |
| Weak 0.22 | 35.8% / 0.487 | 22.0% / 0.479 |
| Rare benefit | 34.0% / 1.663 | 78.3% / 0.741 |
| Rare harm | 3.2% / 0.971 | 2.1% / 0.955 |
| Exact zero | 0.0% / 0.038 | 0.0% / 0.056 |

Across these method and scenario means the largest FCR shift was 2.0 percentage points and the largest width shift was 0.042 outcome units.

The CSV files include paired trial-bootstrap Monte Carlo intervals and the subset where both new loops converged. The reported intervals condition on the fitted mixture. In a trial the participant CATEs are dependent contrasts of the same original treatment model.

## Reproduce

Run these from the stochtree root with NumPy and SciPy installed and the original issue #5 checkpoints available.

```text
python research/sechidis-comparison-2026-12-07/mark-eb-projected/verify_projected.py
python research/sechidis-comparison-2026-12-07/mark-eb-projected/run_projected.py score
python research/sechidis-comparison-2026-12-07/mark-eb-projected/run_projected.py sensitivity
python research/sechidis-comparison-2026-12-07/mark-eb-projected/check_sampling.py
python research/sechidis-comparison-2026-12-07/mark-eb-projected/compare_projected.py
```
