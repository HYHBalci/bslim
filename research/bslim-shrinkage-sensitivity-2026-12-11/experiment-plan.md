# B-SLIM treatment shrinkage sensitivity experiment

> Status update, 14 December 2026. This is the completed exploratory design using seven custom scenarios and directional sign FDR on reporting profiles. The current question uses the original paper's scenarios and patient discoveries above an effect threshold. See the [reorganization plan](../bslim-paper-scale-sweep-2026-12-14/README.md). Historical results below remain specific to their original design.

## Question from the meeting with Mark on 11 December 2026

How sensitive are the existing B-SLIM posteriors, credible intervals and directional FDR to the half-Cauchy scale when there are few treatment coefficients relative to the sample size? The archived trials have 400 patients and two treatment-modifier slopes, with a third slope in the rare-subgroup scenarios. The main hypothesis is that, where the coefficients are well identified, the likelihood supplies enough information that appreciable changes in the prior produce small changes in the posterior. Establish the magnitude of that sensitivity before considering scale selection. The scale grid, discovery rule and replication targets below are proposed design choices.

Each trial's 100 or 200 reporting profiles are contrasts of the same small coefficient vector. Their dependence matters when interpreting both sensitivity and uncertainty in performance. Correlated covariates and a rare subgroup can leave some coefficient directions weakly identified despite the small parameter count. Report these directions separately to determine where the prior still matters.

## Which prior changes

The December comparison used the pinned continuous-outcome, main-effects B-SLIM fit at `5ea43eeffcbd8efc387eb485b71f88f854be5e59`. Its settings included `sample_global_prior = "hc-hs"`, `interaction_rule = "none"`, `regularize_ATE = FALSE` and centered treatment $A-0.5$. With the native design $x$, the hierarchy is

$$
\tau(x)=\alpha+x^\top\beta,\qquad
\alpha\sim N(0,10^2),\qquad
\sigma^2\sim\mathrm{IG}(1,0.001),\qquad
\beta_j\mid\sigma,\lambda_j\sim N(0,\sigma^2\lambda_j^2),\qquad
\lambda_j\sim\mathrm{HalfCauchy}(0,a).
$$

The archived value is $a=1$. The global `tau_glob` in this mode applies to additional product interaction terms, which the archived fit omits. `hn_scale` governs the half-normal global branch. The marker slope in the CATE still multiplies treatment in the outcome equation. [Archived fit driver](../sechidis-comparison-2026-12-07/native-pilot/fit_trials.R) · [Pinned R sampler](../../tmp/bslim-5ea43eeffcbd8efc387eb485b71f88f854be5e59/R/bcf_linear_probit.R) · [Pinned treatment sampler](../../tmp/bslim-5ea43eeffcbd8efc387eb485b71f88f854be5e59/src/horseshoe_samplers_old.cpp)

The main prior diagnostic is **the CATE minus the ATE**, $\Delta(x)=\tau(x)-\mathrm{ATE}=(x-\bar x)^\top\beta$. Here $\bar x$ is the mean covariate vector in the target population. Use the fixed simulation grid and its population weights to define it. The treatment intercept cancels. In uncentered coding, the ATE is $\alpha+\bar x^\top\beta$.

Write each local scale as $\lambda_j=aL_j$ with $L_j\sim\mathrm{HalfCauchy}(0,1)$, and each slope as $\beta_j=\sigma a L_j\epsilon_j$ with $\epsilon_j\sim N(0,1)$. Holding the other draws fixed gives $\Delta_a(x)=a\Delta_1(x)$ jointly across the grid. The centered prior keeps its shape and all central quantile widths multiply by $a$. Tail mass beyond a fixed magnitude $d$ is $P(\lvert\Delta_1(x)\rvert>d/a)$. The same scaling holds for the contrast between any two profiles. Use quantiles and tail probabilities to describe the heavy-tailed marginal prior.

## 1. Check the induced prior before fitting

Use the native covariate coding and the same coefficient draw for every profile within a draw. Compute the weighted ATE from that draw and subtract it from every profile’s CATE. Plot the induced prior for $\Delta(x)$ on representative common and rare profiles and summarize its spread across the grid. Use the paired marker flip as a supplementary contrast. Report central 50%, 90% and 95% widths and probabilities of deviations exceeding magnitudes relevant to the archived scenarios, including 0.22 and 2. Run the prior draws both under the native residual variance prior and conditional on $\sigma=1$, the archived data-generating noise SD. The latter isolates how much shrinkage the slope prior implies at that residual scale.

An illustrative preflight used 250,000 joint prior draws with common random numbers (seed `8720612`). It used the rare scenario population mean $\bar x=(0,0,0.05)$ and compared $(0.5,-0.5,0)$ with $(0.5,-0.5,1)$. It drew the local scales by the half-Cauchy quantile and used $\sigma^2=0.001/E$ with $E\sim\mathrm{Exp}(1)$. The entries are central 95% prior widths in the archived outcome units.

| Local scale $a$ | CATE minus ATE, marker absent | CATE minus ATE, marker present | Paired marker contrast |
| ---: | ---: | ---: | ---: |
| 0.5 | 0.56 | 1.06 | 0.53 |
| 1 | 1.13 | 2.12 | 1.06 |
| 2 | 2.26 | 4.23 | 2.13 |
| 4 | 4.51 | 8.47 | 4.25 |
| 8 | 9.03 | 16.93 | 8.50 |

At scale 1, the prior probability of a departure of at least two outcome units in either direction is about 2.7% at the marker-present example profile. At scale 4 it rises to about 10.0%. The native prior on $\sigma$ has median $\sqrt{0.001/\log(2)}\approx0.038$. In the fitted sweep, retain residual SD draws and compare summaries of $\Delta(x)$ across scales using the ATE from the same posterior draw. Compute the interval for $\Delta(x)$ from those centered draws to preserve the dependence between each CATE and the ATE.

## 2. Refit ordinary B-SLIM across the scale grid

**Grid.** Use $a\in\{0.5,1,2,4,8\}$. This includes tighter shrinkage, the archived setting and three wider settings, with 8 as a stress point. Change only the common scale parameter governing the separate half-Cauchy priors on the treatment slopes. Keep the intercept prior, native feature coding, randomization, prognostic forest, residual variance prior and sampler settings in the comparison. For the Gibbs augmentation, the conditional rate in the auxiliary update changes from $1+1/\lambda_j^2$ to $1/a^2+1/\lambda_j^2$. Keep the initial value and the target prior separate. Validate the scale-1 path against the pinned fit and verify prior quantiles and a small conditional or treatment-only reference before fitting the full bank.

**Pilot and paired sensitivity sweep.** Run the first five trial IDs per archived scenario at each scale. Then use issue #5 trials `7001` through `7350`, with 400 patients per trial and 50 trials per scenario. Reuse exactly the same data, profile grid and truth within each trial. The native scale-1 bank is reusable after the baseline checks. The archived roster is smooth effects with intercepts 0.60 and 1.00, weak effects 0.05 and 0.22, rare benefit, rare harm and exact zero. The rare settings use a marker with 5% prevalence. Reuse the current four-chain diagnostics and check the slopes, rare contrasts and reported CATEs. Compare Monte Carlo error in the 2.5% and 97.5% quantiles and the posterior sign probabilities to observed differences between scales. Extend problematic chains and report unresolved failures by scale. The full grid takes up to 1,750 trial fits including the default, with 1,400 new trial fits if all defaults can be reused. Use the first 35 trials to estimate wall time. [Original generator and diagnostics](../sechidis-comparison-2026-12-07/native-pilot/fit_trials.R) · [Issue #5 bank definition](../sechidis-comparison-2026-12-07/mark-eb-projected/README.md)

**Follow-up simulations guided by the sensitivity results.** If the posterior changes appreciably with scale, repeat the comparison at larger sample size, with the same treatment basis and generating coefficients, to check whether the changes diminish as information increases. Compare common-profile and rare-profile changes. If selecting a scale becomes the next objective, assess the default and at most one or two candidates from either side of the grid on fresh trials. The confirmation panel can include exact zero, weak 0.05, aligned 0.60, rare benefit, rare harm and a sparse-harm setting with $\tau(x)=-2C$. Start with 500 independent trials per confirmation scenario. Around a 5% FDR, the worst-case Monte Carlo SE is about one percentage point with 500 trials. Use about 2,000 per scenario if differences of one percentage point are decision-relevant. These follow-ups depend on what the initial scale sweep reveals.

## 3. Use separate metrics for intervals and discoveries

| Outcome | Rule and summary |
| --- | --- |
| Posterior sensitivity, primary | At each scale compare coefficient and CATE posterior means, SDs, 95% interval endpoints and sign probabilities with scale 1. Report changes in outcome units and relative to the scale-1 posterior SD, together with Monte Carlo error. Include CATE minus ATE using the same joint draws. Summarize typical and largest changes, the fraction of declarations that change, and results for rare and common profiles separately. |
| Interval quality | Compute ordinary 95% equal-tailed intervals. Score the same baseline top 20 on every scale for comparability with December. Also freeze a bottom 20 from the original B-SLIM means in each trial for harm. Report trial-average FCR and mean widths separately for both lists. Report marginal coverage, width and bias within the rare stratum regardless of nomination, plus how many rare profiles each list contains. A secondary analysis lets each scale rerank the profiles before reporting. |
| Directional discoveries | Apply the same rule to every scale on a prespecified grid family. For profile $i$, take the direction with larger posterior probability among $\tau_i>0$ and $\tau_i<0$. Its posterior error probability is one minus that probability. Order the errors and declare the largest prefix whose mean is at most 5%. Count a declaration as false if the sign is wrong or the true effect is zero. Average $V/\max(R,1)$ across trials to estimate frequentist directional FDR. Report benefit and harm separately as well as overall. Include discovery counts, zero-discovery rate and true discovery rates, especially for rare-harm profiles. |
| Population and interval-exclusion summaries | Count distinct grid profiles once in the primary directional FDR. The rare scenario grid represents both marker levels equally while the simulated population is 5% marker-positive. Also report population-weighted summaries using the stored profile weights. As a sensitivity, report the empirical directional FDR of declaring a sign whenever the 95% interval excludes zero. |

FCR is the mean fraction of reported intervals that miss their true CATE. FDR is the mean fraction of positive or negative declarations that are false. The posterior 5% rule targets posterior expected FDP under the model. The simulation estimates repeated-trial FDR. Under exact zero, FDR is the frequency of trials with any declaration. Weak 0.05 effects are genuine positive effects for the zero cutoff. An effect-size threshold for clinically meaningful benefit or harm would define a separate estimand and can be evaluated once its value is agreed.

Report paired differences from $a=1$ with Monte Carlo intervals using whole-trial resampling within scenario. Keep within-trial dependence intact. Put coverage, width, FDR and rare-harm power on the same scale-by-scenario report so a drop in FDR from making fewer calls is visible. Include changes in CATE posterior means, slopes and tails to help explain the performance results.

## How to interpret the sweep

- If the induced priors change markedly while posterior summaries and FDR stay close relative to their Monte Carlo uncertainty, the existing fit is robust to scale over the tested range. This is compatible with strong likelihood information in the low-dimensional model.
- If changes concentrate in rare profiles or correlated coefficient directions, the prior remains influential where the data are less informative. Report that pattern even if the full-population averages barely change.
- If the posterior changes substantially, compare calibration and discovery performance across scales and use the proposed sample-size follow-up to examine why. Any subsequent selection of a preferred scale requires fresh simulation evidence.
- If native fits move but the Mark-updated intervals still look alike, use a small diagnostic subset with the same fixed replacement prior at $a=1$ and the wider candidate. Recompute the native prior density and the posterior-to-prior ratio for each fit. Compare the native posterior, the ratio and the final updated posterior. Refitting the replacement mixture can be added as a distinct check of how much the empirical Bayes refit compensates for the native-prior change.

The 350-trial scale sweep is complete using 1,750 full B-SLIM refits. The C++ treatment transition accepts an explicit half-Cauchy scale in its auxiliary update. Every scale uses fresh chains updating the forest, treatment coefficients, local scales and residual variance. The [full-refit report](full-refit-results/README.md) includes the observed changes, coverage and FDR, convergence diagnostics and reproduction scripts. Coefficient/CATE convergence determines the stopping rule, with local-scale diagnostics reported separately. The earlier importance-weighted calculation is retained as a preliminary analysis. The larger-sample and fresh-trial follow-ups remain conditional on a subsequent research question.
