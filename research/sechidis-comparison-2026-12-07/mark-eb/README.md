# Mark’s empirical-Bayes CATE intervals

This study executes [issue #5](https://github.com/HYHBalci/bcf-linear/issues/5) and the [corrected plan](../native-pilot-overview.tex). Mark van de Wiel’s email supplies the shared-prior proposal and the update, sample, and fit sequence. The [2013 ShrinkSeq article, §3.2](https://pure.eur.nl/ws/portalfiles/portal/117080041/kxs031.pdf) describes the marginal prior-ratio identity and mixture fitting to pooled draws. The [2014 ShrinkBayes article](https://link.springer.com/article/10.1186/1471-2105-15-116) supplies a published precedent for an exact-zero component with two Gaussian slabs. Its Spike-Gauss-Gauss example ties the slab means by reflection and shares their variance. This implementation fits each slab location and spread independently, following the general signed example in the email.

## Prior families

Use the synthetic trial outcome unit throughout. Let the components be ordered as negative, central, positive. Each Gaussian slab has an estimated mean of the designated sign, with magnitude in `[.01, 4]`, and a separate estimated SD in `[.025, 4]`. The lower SD bound defines a finite mixture ML problem by preventing a Gaussian from collapsing onto one sampled value. The location bounds keep the slab labels defined at the limits. The upper bounds are implementation choices on the synthetic outcome scale.

| Family | Central component | Free parameters |
| --- | --- | --- |
| Continuous | `N(0, sd0²)` with estimated SD in `[.025, 4]` | Two proportions, two signed means and three SDs (7) |
| Exact zero | `δ0` with an estimated mass | Two proportions, two signed means and two SDs (6) |

Weights sum to one. The Gaussian weights use a softmax with nonreference logits bounded to `[-18, 18]` for numerical stability. For the atom family, the central mass is the sampled fraction at zero, including exact 0 and 1, and a single logit describes the conditional continuous mixture. The Gaussian central weight is a component membership probability. The atom’s weight is a probability of an exactly zero CATE under the fitted prior.

## Native prior and posterior reconstruction

The model is the pinned, continuous-outcome, main-effects B-SLIM build `0.1.1.9005` at `5ea43eeffcbd8efc387eb485b71f88f854be5e59`. `fit_trials.R` checks the package version and location, the pinned source fingerprint, and the installed sampler body. It centers the outcome and disables outcome and covariate standardization, adaptive coding, and interactions. The treatment regressor is `A − .5`; switching from control to treated changes that regressor by one. With `h = (1, x)`, the effect is `hᵀb` on the original synthetic outcome scale. All four chains check these projections against the public predictor. Fixture 0 checks every participant. The pinned training slot `tau_hat_train` stores a single final coefficient state under this coding.

The treatment intercept has independent prior `N(0, 100)`. The unlinked hc-hs main slopes have conditional variances `σ² λj²` with independent half-Cauchy(1) local scales and `σ² ~ IG(1, .001)`. Conditional on those scales, the induced CATE prior is `N(0, 100 + σ² Σ (xj λj)²)`. `induced_prior` evaluates it by Fourier inversion. The half-Cauchy factor at frequency `u` is `erfcx(|u xj| σ / √2)`. The remaining positive-frequency and log-exponential integrals use Gauss–Legendre quadrature. The code integrates over the shared variance once for the full product of slope factors.

For each retained nuisance draw the code recovers the joint Gaussian conditional of the intercept and slopes, using the centered outcome less the corresponding forest, the treatment design, residual variance, and local scales. Averaging the projected conditional normals gives the original marginal posterior. The main calculation bins conditional means and log SDs and convolves with positive Gaussian kernels. The original CATE prior and posterior depend on the profile. The posterior update uses their ratio `ri(t)` and preserves the original conditional nuisance prior given that profile’s CATE.

## Estimation and reporting

At every iteration, each of the 400 participant rows contributes exactly the same number of draws, including duplicate covariates if present. The reporting grid supplies no learning rows. Each continuous component contributes its one-dimensional integral of `ri(t)` against the weighted Gaussian density. The exact atom contributes `p0 ri(0)` directly. Density integrations use regular midpoint bins, with zero as a bin boundary. Inverse-CDF sampling uses a randomized systematic sample within each profile, with independent uniform offsets across profiles. Fixed offsets across iterations reduce iteration-to-iteration numerical noise. The fit compresses the sampled grid-center values to their counts for the same pooled log likelihood. Atom draws are counted separately.

For a continuous mixture, the bounded Gaussian mixture log likelihood is optimized locally by L-BFGS-B with its analytic gradient. For the atom family, `p0` is the fraction of samples drawn from the atom. The conditional two-Gaussian log likelihood uses all the continuous draws. Unidentified slab parameters are retained when the sampled mass is entirely on the atom. The loop uses two prespecified starts in `mixture_update.py`; it selects the final iterate with the highest mean log normalizing integral over the 400 profiles. Both trajectories, convergence flags, and parameter estimates are retained. The starting parameters, SD and location constraints, quadrature and sampling settings, and stopping rule are implementation choices.

The primary intervals are inclusive 95% equal-tailed intervals. EB endpoints come from the normalized posterior at the selected fitted prior, using the generalized inverse at any jump. Equal tails give a common comparison rule and can produce `[0, 0]` under the exact-zero model. Each method uses the same 20 distinct reporting-grid profiles, nominated once by largest original posterior mean with grid order breaking ties. The tolerance method uses the existing two-sided 95%-assurance/90%-content calculation on the entire original grid and all joint draws.

The protocol uses 64 draws per participant per iteration, CATE grid spacing .008 and log-SD bin spacing .035. The loop stops when the maximum range across the last five updates is at most .002 for the prior CDF and .00010 for the mean log normalizing integral, with successful inner fits in that window. It caps at 240 updates. The initial weights, means and SDs are in `initial_priors`; `results/protocol.json` records the settings and source hashes fixed before fresh-trial scoring. The first trial in each scenario also has a separately seeded, 256-draw refit on a .004 grid. Each sensitivity case evaluates the primary fitted prior on the finer grid as an integration-only check.

These are plug-in empirical-Bayes intervals. The participant CATEs share coefficients and reuse the same trial outcomes. The average log normalizing integral is a composite fitting score across dependent margins. Profile-wise prior replacement yields individual marginals under one-profile changes of measure. Repeated-trial coverage is evaluated empirically, with the randomized trial as the independent unit.

## Fresh comparison and metrics

Use IDs `7001:7350`, 50 trials in each of the same seven pilot settings, including both smooth strengths, both weak constants, rare benefit, rare harm, and an exact-zero control. The data and chain seeds are deterministic functions of the new IDs. Fixture 0 belongs to the numerical checks. The scenario definitions and exact generators are in `../native-pilot/fit_trials.R`.

Within each trial, FCR is the fraction of 20 intervals missing their true CATE. Report its trial mean alongside mean width, paired differences, new misses, rescues, counts of selected rare profiles and coverage on rare, weak, and exact-zero strata. Weak nonzero is defined as `0 < |CATE| ≤ .25`. Estimate Monte Carlo uncertainty by resampling whole trials within each scenario, keeping all method comparisons paired. A zero observed miss rate is accompanied by a binomial upper bound using the trial-level event of any misses. Keep finite final iterates when a loop reaches its cap and report how often this occurs. Record failures separately, report the common complete-pair denominator and show bounds that account for missing trials.

## Reproduce from the workspace root

Use R with `jsonlite` and the pinned [`bslim` installation and source tree](https://github.com/HYHBalci/bslim/tree/5ea43eeffcbd8efc387eb485b71f88f854be5e59). Set `BSLIM_LIB` and `BSLIM_SOURCE` if they are outside the original `tmp/issue4-bslim-lib` and `tmp/bslim-<pin>` layout. The original workspace reads the engine and historical tolerance implementation from the sibling `bcf-linear` checkout. The archive supplies exact snapshots of both files. Install the Python packages in `requirements.txt` and keep the directory layout in the archive. Run the following commands from its root.

```text
python research/sechidis-comparison-2026-12-07/mark-eb/run_study.py fit --first 0 --last 0 --workers 1
python research/sechidis-comparison-2026-12-07/mark-eb/verify_update.py
python research/sechidis-comparison-2026-12-07/mark-eb/run_study.py fit --workers 7
python research/sechidis-comparison-2026-12-07/mark-eb/run_study.py score --workers 7
python research/sechidis-comparison-2026-12-07/mark-eb/verify_update.py --fresh-sensitivity
python research/sechidis-comparison-2026-12-07/mark-eb/summarize.py
python research/sechidis-comparison-2026-12-07/mark-eb/make_report.py
```

`fit` accepts `--rscript` for a non-PATH installation. Checkpoints default to `tmp/mark-eb-issue-5`. Run with `--work` to keep replicates separate. Fit and score stages resume from completed JSON checkpoints, with the corresponding binary bank written before its JSON metadata. Use a fresh directory after changing the protocol. `results/` contains the report inputs, including trial-level metrics, the selected intervals, the numerical checks, and compressed iteration traces.

For a full refit from the reproducibility archive, pass `--work tmp/mark-eb-new` to both `run_study.py` commands for the fresh run, the sensitivity refit, and `summarize.py`. The archive contains the scored checkpoints for all 350 trials and the native fixture bank. Running `summarize.py` from the extracted archive regenerates all comparison tables using the stored scored checkpoints. `verify_update.py` rechecks the supplied fixture without an R installation. The frozen fresh runs can be regenerated with the pinned R runtime.
