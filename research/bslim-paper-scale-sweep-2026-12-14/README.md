# Reorganization plan for the B-SLIM prior-scale experiment

Date: 14 December 2026

Status: source audit, interaction-enabled C++ scale kernel (`0.000e+00` exact replay & algebraic oracle validation), pre-fit induced-prior check, and a **50-replicate/cell concentrated study** (150 paired datasets / 450 fits across 3 $\mu_{\text{nonlin}}$ scenarios at $a \in \{0.5, 1, 8\}$) are **complete** — see [results/concentrated150_final/README.md](results/concentrated150_final/README.md). Remaining 5 cells and scales $a \in \{2, 4\}$ of the full 350-dataset plan are pending.

Tracking issue: [bcf-linear #6](https://github.com/HYHBalci/bcf-linear/issues/6).

For checkout, setup and the exact continuation point, see [LAPTOP_CONTINUE.md](LAPTOP_CONTINUE.md).

## 1. Research question and scope

Does changing the half-Cauchy scale in the original B-SLIM coefficient prior materially change the CATE posterior, credible-interval coverage and width, and patient-level false discoveries above an effect threshold?

Use the original B-SLIM manuscript's simulation scenarios. The seven custom smooth, weak, rare-benefit, rare-harm and zero scenarios belong to the completed exploratory study. Its numerical results describe that design. Its directional sign FDR on a reporting grid answers a different question from the requested patient-level threshold analysis.

The immediate comparison is ordinary B-SLIM fitted afresh at each scale. Mark's posterior replacement and the proposed Scott extension remain separate projects. The Scott extension remains untested.

## 2. Establish one source of truth

The local manuscript located during planning is [methodology-8.3.3.tex](https://github.com/HYHBalci/bcf-linear/blob/66c9407c10c3b8fb683f7c537efcb07c5ce181cd/Summary/methodology-8.3.3.tex), *A Semi-parametric BART for estimating heterogeneous treatment effects*, by Yusufhan Balci, Mark van de Wiel and Jeroen Hoogland. The relevant sections are `subsec:simulation_dgp`, `subsec:treatment_scenarios` and Performance Measures.

The available generator is [R/helios/data_generator.R](https://github.com/HYHBalci/bcf-linear/blob/66c9407c10c3b8fb683f7c537efcb07c5ce181cd/R/helios/data_generator.R). Check the manuscript version against the intended paper and freeze file hashes before creating datasets. This is the working source identification, pending the source audit. The current research repository also contains newer manuscript revisions, which must be reconciled in that audit.

The paper specifies the following four scenarios.

| Scenario | True CATE |
| --- | --- |
| Homogeneous | \(\tau(x)=3\) |
| Linear interaction | \(\tau(x)=1+2x_2x_4\) |
| Heavy saturation | \(\tau(x)=0.5+4/[1+\exp(-2.5x_1)]\) |
| Mild saturation | \(\tau(x)=0.5+4/[1+\exp(-0.4x_1)]\) |

All four are crossed with both original prognostic functions

\[
\mu_{\rm lin}(x)=1+g(x_5)+x_1x_3,\qquad
\mu_{\rm nonlin}(x)=-6+g(x_5)+6|x_3-1|,
\]

where \(g(1)=2\), \(g(2)=-1\) and \(g(3)=-4\). Preserve the paper's independent covariates, binary coding, categorical sum contrasts, targeted treatment assignment and unit residual variance. The outcome equation is \(Y=\mu(X)+(Z-0.5)\tau(X)+\epsilon\).

The generator's defaults require care. Its `z_diff=FALSE` generates uncentered treatment in the outcome equation. Reproducing the manuscript equation requires the explicit centered setting. Its extra `complex_interaction` option is outside the manuscript's four-scenario roster.

The audit must record the fitted treatment coding, propensity handling, forest settings, outcome transformations, eligible interaction basis and all priors. Some `run_simulations_n*.R` files in the local HELIOS folder are empty. Recover the actual fitting configuration from a substantive script or version history before calling the analysis a paper reproduction.

## 3. Define patient discoveries before fitting

The manuscript evaluates the top 10%, 25% and 50% of true responders. For each tier \(q\), use the empirical true-CATE quantile in that simulated cohort

\[
\delta_{r,q}=Q_{1-q}\{\tau_{\rm true}(X_{ri})\}_{i=1}^{n_r}.
\]

The paper's declaration rule is

\[
S_{r,a,q}=\{i:L^{95\%}_{ri,a}>\delta_{r,q}\},
\]

where \(L^{95\%}\) is the lower endpoint of the ordinary two-sided, equal-tailed 95% CATE interval from the fit at scale \(a\). For a continuous posterior this corresponds to posterior probability above the effect cutoff exceeding 0.975.

Use the top-quartile tier as the primary readout and report the 10% and 50% tiers alongside it. These are three evaluations of the same fitted draws. They require no additional MCMC fits. The truth-based cutoffs are simulation benchmarks. A clinical cutoff in outcome units would be specified separately. The earlier custom value 1.2 is not carried into this design automatically.

For every trial, scale and tier, save

\[
R=|S|,\qquad
V=\sum_{i\in S}\mathbf 1\{\tau_{\rm true}(X_i)\leq\delta\},\qquad
\operatorname{FDP}=\frac{V}{\max(R,1)}.
\]

Estimate frequentist FDR by averaging FDP across independent simulated trials within each scenario and design cell. Also report selected count and proportion, correct discoveries, sensitivity among true above-threshold patients, and the frequency of no discoveries. This makes changes in false discoveries interpretable alongside how many patients are selected.

Treat ties explicitly. In the homogeneous scenario the quantile cutoff is 3 and every patient's true effect equals 3. Under the strict above-threshold definition there are no true responders. All declarations are false, FDR equals the probability of any declaration, and sensitivity is undefined. Arbitrary patient-ID tie breaking would manufacture responder labels and will not be used.

## 4. Vary a clearly specified coefficient prior

Keep the scale grid \(a\in\{0.5,1,2,4,8\}\), with 1 as the reference. The proposed primary sweep changes the common scale of the local half-Cauchy priors in both the main-effect and interaction blocks

\[
\lambda_j,\lambda_{jk}\sim\mathrm{HalfCauchy}(0,a),\qquad
\lambda_{\rm glob}\sim\mathrm{HalfCauchy}(0,1).
\]

Preserve the paper's conditional coefficient priors

\[
\beta_j\mid\sigma,\lambda_j\sim N(0,\sigma^2\lambda_j^2),\qquad
\beta_{jk}\mid\sigma,\lambda_{jk},\lambda_{\rm glob}
\sim N(0,\sigma^2\lambda_{jk}^2\lambda_{\rm glob}^2).
\]

Record this choice explicitly because changing the main-effect locals, interaction locals or interaction global scale are different experiments. Separate block-specific sweeps can follow if the primary result needs explanation.

The existing research kernel explicitly rejects interactions. It is an audited starting point for the main-effect update. Extend and verify the corresponding interaction-local update and the unchanged conditional transitions before using the paper's model. At scale 1, check agreement with the pinned, unmodified sampler using identical data, settings and seeds wherever exact replay is possible.

Every scale receives a complete fit from fresh chains updating prognosis, treatment coefficients, shrinkage parameters and residual variance. Save the exact basis and parameter mapping. CATE draws must agree with treatment-minus-control predictions after undoing any outcome transformations.

Before likelihood fitting, simulate the joint induced prior for \(\tau(X_i)-n^{-1}\sum_j\tau(X_j)\) and report central quantile widths at each scale. Use shared coefficient draws across patients. Show both the native residual-variance prior and fixed \(\sigma=1\) to explain its contribution. Posterior comparisons use the new fitted draws directly.

## 5. Use a staged, explicit replication budget

The paper's complete synthetic grid is four scenarios, two prognostic functions and six sample sizes \(n\in\{250,500,750,1000,1500,3000\}\), with 200 replicates per cell. Repeating that full grid at five scales would require 48,000 fits before chain extensions. The earlier request for 350 trials in total is a substantially smaller experiment.

**Recommended first pass within the existing 350-dataset budget.** Use all four original scenarios and both prognostic functions at the paper's \(n=500\). This gives eight cells with 43 or 44 independent datasets each. Assign the six extra datasets deterministically in a saved roster. Each dataset is reused across all five scales, yielding 1,750 full fits before extensions. This is an original-scenario scale experiment at one paper sample size. It is not the complete paper sample-size grid.

**Preflight.** Use the first two roster datasets in each of the eight cells at all five scales, giving 80 fits included in the eventual 1,750. First certify the generator and sampler, then assess timings, storage and convergence. Only verified preflight fits enter the final bank.

**Expansion.** If the first pass shows changes that matter or leaves the key conclusion uncertain, add prespecified original sample sizes and independent replications where they resolve that uncertainty. Report the first pass and any fresh confirmation separately. A preferred scale would require confirmation on fresh trials.

With approximately 44 trials in a cell, FDR near 5% can have Monte Carlo SE as large as about 3.3 percentage points. The first pass can reveal substantial changes. It cannot reliably establish small FDR differences or precise control at 5%. At a mean FDP near 0.05, 500 trials give an upper MCSE bound near one percentage point and 2,000 near half a point. Use observed trial-level and paired-difference variances to assess the actual precision.

## 6. Report estimation, intervals and discoveries together

| Question | Required summaries |
| --- | --- |
| Does the posterior move? | Paired changes from scale 1 in CATE means, SDs, interval endpoints, widths and probabilities of exceeding each cutoff. Include treatment coefficients, residual SD and CATE departures from the cohort ATE. |
| Are intervals calibrated? | Ordinary 95% coverage and mean width across all actual patients. Also coverage and FCR among declared patients, with empty-selection frequency. |
| Does selection composition explain interval changes? | In a secondary comparison, freeze scale-1 responder identities and compare coverage and width on those same patients across scales. |
| Are patient discoveries reliable? | FDR, selected count, true-discovery count, sensitivity and no-discovery frequency for every tier. |
| Is computation adequate? | Four-chain coefficient/CATE diagnostics, effective sample sizes, posterior-tail Monte Carlo uncertainty, extensions, failures and runtime by scale. |

Use actual cohort patients with equal patient weights. Average within trial and then across trials. Estimate uncertainty and paired differences by resampling whole trials within each design cell. Each trial's patients share a fitted surface. Their count does not equal the number of independent simulation replications.

Target rank-normalized and folded split Rhat below 1.01 and bulk/tail ESS above 400 for coefficients and prespecified CATE summaries. Check Monte Carlo uncertainty near the decision boundary and interval tails. Extend runs where numerical error could explain a scale difference or declaration change. Save local/global shrinkage diagnostics separately and investigate their relationship with the CATE diagnostics. Report unresolved fits explicitly and preserve pairing across scales.

The earlier fixed top-20 profile analysis remains documented in the exploratory study. Patient-threshold declarations have a variable count in this revised analysis.

## 7. Organize files by scientific status

Use this folder as the entry point for the revised study. Implement the following layout after the planning stage.

```text
bslim-paper-scale-sweep-2026-12-14/
  README.md                 this plan and current status
  sources/                  manuscript/code hashes and source reconciliation
  config/                   frozen design, scale grid, seeds and trial roster
  src/                      generator wrapper, fitting, scoring and reporting
  validation/               generator and sampler verification evidence
  data/                     immutable simulated cohorts and true CATEs
  runs/                     fit manifests, checkpoints and convergence summaries
  results/                  patient/trial summaries and paired comparisons
  report/                   academic LaTeX report, tables and figures
```

Retain the December 11 exploratory study and its raw banks at their current paths so existing references remain valid. Label its plan and full-refit report as superseded for the current scientific question. Keep importance-reweighted preliminary calculations, genuine MCMC refits and untested method proposals distinguishable. Copy reusable code into the revised workflow only after removing its hard-coded custom scenarios, trial IDs, reporting-grid assumptions and main-effects restriction.

## 8. Execution order and deliverables

1. Finish the source audit and write the eight-cell design roster, including the exact fitting configuration and quantile convention.
2. Verify the original generator, categorical encoding, centered outcome equation and patient truth labels.
3. Implement and verify the local-scale change in the full interaction model, including the scale-1 reference and induced-prior checks.
4. Complete and inspect the 80-fit preflight, then estimate the remaining computing cost.
5. Run the paired 350-dataset first pass, score the prespecified rules, and report paired uncertainty and unresolved numerical issues.
6. Produce one scenario table, one coverage/width table, one patient FDR/discovery table and a posterior-sensitivity figure, with the exact evaluation rules stated beside them.
7. Prepare a corrected academic report that identifies the exploratory report's different design and metric. Send the completed replacement under the existing email instruction after verification.

The present task stops at this plan. No generator, sampler or scoring implementation has been changed for the revised experiment.
