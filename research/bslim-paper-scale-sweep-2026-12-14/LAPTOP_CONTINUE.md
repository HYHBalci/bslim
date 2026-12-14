# Continue the B-SLIM scale study on another machine

Date: 14 December 2026

Branch in both repositories: `bslim-paper-scale-sweep-2026-12-14`.

The experiment is tracked in [bcf-linear issue #6](https://github.com/HYHBalci/bcf-linear/issues/6).

## Obtain the matching checkouts

Keep the folders named `stochtree` and `bcf-linear` beside one another. The original stochtree remote now redirects to `HYHBalci/bslim`.

```sh
git clone --branch bslim-paper-scale-sweep-2026-12-14 https://github.com/HYHBalci/bslim.git stochtree
git clone --branch bslim-paper-scale-sweep-2026-12-14 https://github.com/HYHBalci/bcf-linear.git bcf-linear
```

For existing clones, run the following in each repository with local edits committed or stashed.

```sh
git fetch origin
git switch bslim-paper-scale-sweep-2026-12-14
git pull --ff-only
```

The B-SLIM branch starts from `5ea43eeffcbd8efc387eb485b71f88f854be5e59`, the source used by the completed scale refits. The research branch starts from the current `bcf-linear` master at `66c9407c10c3b8fb683f7c537efcb07c5ce181cd`.

## Current scientific status

- Start with [the reorganization plan](README.md).
- The December 11 custom-scenario sweep is complete and exploratory. Its [full-refit report](../bslim-shrinkage-sensitivity-2026-12-11/full-refit-results/README.md) contains genuine MCMC refits, coverage, widths, directional grid FDR and convergence summaries.
- The current task is the original paper's four scenarios and patient discoveries above a CATE threshold. Its source audit, interaction-enabled scale kernel, simulation roster and fitting runs are pending.
- The current proposal uses the same five scales and 350 new datasets in total, at n=500 across four scenarios and two prognostic functions. It requires 1,750 fits before extensions.
- The Scott extension remains untested. Keep it separate from the scale experiment.

## Set up the runtime

Use R with a C++17 toolchain, Rtools on Windows, Python 3 and Git. R 4.4.3 was used for the completed refits. Run these commands from `stochtree`.

```sh
git submodule update --init --recursive
Rscript research/bslim-paper-scale-sweep-2026-12-14/bootstrap.R --install
python -m pip install -r research/bslim-paper-scale-sweep-2026-12-14/requirements.txt
Rscript research/bslim-paper-scale-sweep-2026-12-14/bootstrap.R --check
```

The bootstrap builds the source on this branch into `tmp/issue4-bslim-lib`, checks the sampler fingerprint and checks the matching research helper. Dependencies are obtained from CRAN. An existing pinned installation can be selected with `BSLIM_LIB` and `BSLIM_SOURCE`. The check does not fit any models.

Use `RSCRIPT` or the orchestrator's `--rscript` option when Rscript is outside PATH. No fixed username or R installation directory is required by that orchestrator.

## What is included and what remains local

The commits include the research code, the current plan, compact synthetic result tables, verification summaries and available figures. Historical preliminary importance-weighted calculations are kept alongside the subsequent full MCMC refits with their status identified.

The raw original and scale-refit MCMC checkpoints live in `tmp/mark-eb-issue-5` and `tmp/bslim-full-scale-refits-20261211` on the desktop, about 0.53 GB in total. They are outside Git. Existing result tables can be read immediately. Regenerating those old reports from posterior draws requires copying the two folders separately or rerunning the archived fits. Compiled DLLs are rebuilt on the destination machine.

If copying the scale-refit checkpoints, rebuild the kernel so its manifest uses local DLL paths

```sh
Rscript research/bslim-shrinkage-sensitivity-2026-12-11/build_native_scale.R
```

The following commands reproduce or resume the **old exploratory study**. They are not entry points for the pending paper-scenario experiment.

1. To regenerate the original archive, set `BSLIM_PILOT_WORK=tmp/mark-eb-issue-5` and `BSLIM_PILOT_PARTICIPANTS=1`, then run `Rscript research/sechidis-comparison-2026-12-07/native-pilot/fit_trials.R 7001 7350`.
2. Build the scale kernel with the command above.
3. Run `python research/bslim-shrinkage-sensitivity-2026-12-11/run_full_refits.py --workers 4`.
4. Score with `python research/bslim-shrinkage-sensitivity-2026-12-11/score_full_refits.py`.
5. Generate the historical LaTeX note with `python research/bslim-shrinkage-sensitivity-2026-12-11/prepare_academic_note.py`. Compile `academic-note.tex` from its `full-refit-results` directory with a LaTeX installation.

## First task when resuming

Reconcile the manuscript revisions and recover the substantive original fitting script. Verify the four scenario formulas, centered outcome equation, categorical encoding, propensity handling and interaction basis. Then implement and validate the interaction-local half-Cauchy scale change at scale 1. The existing scale kernel intentionally rejects interactions and cannot run the revised study unchanged.
