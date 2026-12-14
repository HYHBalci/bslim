# Native B-SLIM selected-interval pilot

## Scope correction following Mark's email

This pilot evaluates restricted implementation choices. The two-component fits fix both component locations at zero and the narrow SD at .10. The signed fit fixes all component locations and SDs and estimates only proportions. They use a population-weighted composite evidence objective. The fixed and capped variants were additional implementation comparisons.

Mark's email proposes iteratively updating the CATE posteriors, sampling from them, and fitting the mixture hyperparameters by maximum likelihood to those samples until convergence. His hyperparameters include nonzero component locations and component spreads. This full loop has not been evaluated in the pilot. The reported numbers apply to the coded variants. The corrected native-pilot-overview.tex in the parent directory specifies the procedure from the email.

The six primary scenarios use 50 randomized trials each, with a separate 50-trial exact-zero control. Each trial has 400 people. IDs 1–350 interleave the seven scenarios in the order in `fit_trials.R`. ID 0 is an independent numerical precheck and is excluded from all performance tables. The full study uses 20 distinct original-posterior-mean nominations per trial.

## Results

- `results/comparison.csv` — FCR, mean width, paired differences, trial-level uncertainty, rare-stratum denominators, numerical-failure bounds and other metrics. Fractions are on the 0–1 scale.
- `results/paired_trial_metrics.csv` — one row per trial and interval method, including rescues and new misses.
- `results/selected_profile_intervals.csv.gz` — all interval endpoints, true effects, profile IDs, target shares and method labels on the same reporting sets.
- `results/fitted_priors_and_diagnostics.csv` — fitted weights, slab scales and convergence diagnostics. A blank slab scale means it is unidentified at an all-narrow fit.
- `native_grid_check.json` and `results/quadrature_audit.csv` — precheck and post-fit numerical validation.
- `results/native-pilot-results.tex` and the rendered PDF — readable results.

## Reproduce from the stochtree root

Use the pinned B-SLIM installation, its source checkout, and the sibling bcf-linear repository used for the existing simulation and tolerance code. The fit checks the installed sampler body against the pinned source; the band is sourced from R/subgroup/bands.R in the sibling repository. Python requires NumPy. R requires the native installation and jsonlite. Use one BLAS thread per worker for these small matrices. Runtime checkpoints are in tmp/sechidis-native-pilot-20261207. Use a clean workspace for a wholly new replication.

1. Run `Rscript --vanilla research/sechidis-comparison-2026-12-07/native-pilot/fit_trials.R 0 0`, then `python research/sechidis-comparison-2026-12-07/native-pilot/score_trials.py --check`.
2. Run the same R fit script with arguments `1 350`. Disjoint workers can instead use `1 350 4`, `2 350 4`, `3 350 4` and `4 350 4`. Each chain saves sufficient statistics for recomputing conditional treatment-coefficient distributions together with sampled coefficients, local scales and variances.
3. Run `Rscript --vanilla research/sechidis-comparison-2026-12-07/native-pilot/audit_fits.R 1 350`. It checks split rank-normalized and folded Rhat, bulk ESS and tail ESS across the actual retained coefficient draws and all grid contrasts, extending chains as needed. The optional verify_ranks.py accelerates certification of passing banks using a separate implementation of split Rhat and the recorded bulk/tail ESS.
4. From the project root, run the Python scripts in this order using their project-relative paths: `score_trials.py`, `check_selected.py`, `summarize.py`, `weight_example.py`, and `make_report.py`. If resuming a coarse rare-benefit run, give the scoring script `--refine-rare`. A fresh run automatically uses the refined calculation for this entire setting. The independent check uses a separate original-prior sample and holds the fitted mixture parameters fixed. Run `plot_comparison.R` with Rscript for the paired plot, then compile `results/native-pilot-results.tex` with PDFLaTeX.

## Fixed comparison choices

Native sampler pin 5ea43eeffcbd8efc387eb485b71f88f854be5e59; 10 prognostic trees; known randomization probability 0.5; four independently seeded chains; 500 warm-up iterations per chain. Fit and target scale are the synthetic outcome unit. The prior replacement is on each marginal CATE, retaining the native conditional nuisance prior. All EB variants use the same fitted model and the whole panel to learn their shared hyperparameters. The legacy two-sided band retains its original count-content guarantee on the complete grid.

Labels: ordinary = original 95% equal-tailed interval; tolerance = historical 95%-assurance/90%-content two-sided band; fixed = p=.5, s=1; weight_only = learned p, s=1; free = learned p and s; signed = learned proportions at fixed means −1, 0, 1 and SDs .75, .10, .75; capped = learned p constrained to at most .8 with s=1. The two-component spike is a continuous N(0,.1²). This run does not fit an exact atom, use a support-based reporting fallback, or tune a new focused tolerance bound.

The published miss rate is averaged over trials, with inclusive interval endpoints. The scenario truths and all fitting seeds are in fit_trials.R. The score is applied after selection and interval construction. Confidence intervals on paired differences are descriptive Monte Carlo bootstrap intervals, not evidence for clinical efficacy.
