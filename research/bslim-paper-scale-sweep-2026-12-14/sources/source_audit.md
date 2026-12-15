# Source Audit & Reconciliation — B-SLIM Paper-Scenario Scale Sweep

Date: 14 December 2026  
Branch: `bslim-paper-scale-sweep-2026-12-14`  
Tracking issue: `HYHBalci/bcf-linear#6`

## 1. Canonical Manuscript & Simulation Code

| Component | Canonical Path (in sibling `bcf-linear` @ `28ddf14c`) | Notes |
|---|---|---|
| Submitted manuscript | `submission/statistics-in-medicine-2026-11-05/manuscript/methodology-8.3.8.tex` | Preserves scientific text, equations, and numerical tables of 8.3.7; updates formatting, bibliography, and AI Assistance disclosure. |
| Submitted supplement | `submission/statistics-in-medicine-2026-11-05/manuscript/methodology-8.3.8-supplement.tex` | Section S5 (`sec:computational_details`) specifies exact full conditionals, BART prior, and Gibbs algorithm; Tables S2–S4 give Homogeneous and Heavy/Mild Saturation selection baselines. |
| Canonical fitting code | `submission/paper-8.3.5/simulations/R/{main.R,common.R,data_generator.R,metrics.R}` | Protocol `spbart-8.3.5-interactions-v5`. Replaces the empty `R/helios/run_simulations_n*.R` placeholders and matches `methodology-8.3.8.tex` verbatim. |
| Preceding Helios suite | `submission/helios-gibbs-8.3.3/R/{main.R,common.R}` | Protocol `helios-gibbs-8.3.3-easy-v4`. Identical B-SLIM sampler settings except main-effects-only `arm::bayesglm(z ~ .)` propensity. |
| Pinned `bslim` source | `HYHBalci/bslim` (`5ea43eeffcbd8efc387eb485b71f88f854be5e59` / `2480ef55`) | Package `bslim` version `0.1.1.9005`, `Config/VarianceFix: hchs-scoped-full-conditional-fixed-external-20261002`. |

## 2. Reconciled Fitting Configuration

- **Data generator (`generate_data_medical`):**
  - `n = 500`, `RCT = FALSE`, `z_diff = 0.5`, `contrast_binary = TRUE`, `BCF = FALSE`, `sigma_sq = 1`.
  - Independent covariates: $x_1, x_2, x_3 \sim \mathcal{N}(0,1)$, $x_4 \in \{-1, +1\}$ with prob $0.5$, $x_5 \in \{1, 2, 3\}$ uniform, encoded via two sum-contrast columns `x5_1, x5_2` (`contr.sum(3)`).
  - Prognostic functions: $\mu_{\text{lin}}(x) = 1 + g(x_5) + x_1 x_3$, $\mu_{\text{nonlin}}(x) = -6 + g(x_5) + 6|x_3 - 1|$ with $g(1)=2, g(2)=-1, g(3)=-4$.
  - Four CATE scenarios: Homogeneous $\tau(x)=3$; Linear interaction $\tau(x)=1+2x_2x_4$; Heavy saturation $\tau(x)=0.5+4/[1+\exp(-2.5x_1)]$; Mild saturation $\tau(x)=0.5+4/[1+\exp(-0.4x_1)]$.
  - Targeted assignment: $\pi(x_i) = \mathrm{clip}_{[0,1]}(0.8\Phi(3\mu(x_i)/s - 0.5x_{i1}) + 0.05 + u_i/10)$, $z_i \sim \mathrm{Bernoulli}(\pi(x_i))$, $y_i = \mu(x_i) + (z_i - 0.5)\tau(x_i) + \varepsilon_i$, $\varepsilon_i \sim \mathcal{N}(0, 1)$.
- **Propensity model:** External Bayesian logistic regression with main effects and all pairwise interactions (`pairwise_logistic_propensity` from `paper-8.3.5`, ordered QR full-rank basis, `prior.scale = 2.5, prior.df = 1`, `prior.scale.for.intercept = 10, prior.df.for.intercept = 1`, `scaled = TRUE`), fixed across chains and passed into the prognostic forest (`propensity_covariate = "mu"`).
- **B-SLIM sampler (`bslim::bcf_linear_probit`):**
  - `standardize = TRUE`, `standardize_cov = FALSE`, `propensity_covariate = "mu"`, `adaptive_coding = FALSE`, `control_coding_init = -0.5`, `treated_coding_init = 0.5`, `Z_train = z_binary - 0.5`.
  - `sample_global_prior = "hc-hs"`, `unlink = TRUE`, `gibbs = TRUE`, `hn_scale = 1`, `regularize_ATE = FALSE`, `interaction_rule = "continuous_or_binary"` (14 interaction pairs across 6 columns, excluding `x5_1:x5_2` → 21 linear CATE parameters: $\alpha$, 6 main effects, 14 interactions).
  - `sample_sigma2_global = TRUE`, `sigma2_global_init = 1`, `sigma2_global_shape = 1`, `sigma2_global_scale = 0.001`.
  - Prognostic BART forest defaults: `num_trees = 250`, `alpha = 0.95`, `beta = 2.0`, `min_samples_leaf = 5`, `max_depth = 10`, `sample_sigma2_leaf = TRUE`, `sigma2_leaf_shape = 3`.
- **Prior-scale sweep:**
  - $\lambda_j \sim \mathrm{HalfCauchy}(0, a_{\text{main}})$, $\lambda_{j,k} \sim \mathrm{HalfCauchy}(0, a_{\text{int}})$, $\lambda_{\text{glob}} \sim \mathrm{HalfCauchy}(0, 1)$.
  - Primary joint sweep sets $a_{\text{main}} = a_{\text{int}} = a$.
  - Concentrated local trial uses 50 replicates per cell across 3 $\mu_{\text{nonlin}}$ cells (Homogeneous, Linear interaction, Mild saturation) at bracketing scales $a \in \{0.5, 1, 8\}$ (450 fits), with 4 chains, `num_gfr = 25`, starting at `burnin = 1000, draws = 1000` (4,000 pooled draws) and adaptive doubling up to `4000` per chain until rank/folded split $\hat{R} < 1.01$ and bulk/tail ESS $> 400$ for all coefficients and CATE summaries.
