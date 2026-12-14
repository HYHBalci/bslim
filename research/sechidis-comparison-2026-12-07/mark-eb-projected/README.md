# Projected spike-and-slab prior for the same selected CATE intervals

## Sketch check

The [meeting notes](../proposal.tex#L232) describe the two-component drawing and a Gaussian slab with variance `s² k_i`. For an isotropic Gaussian coefficient slab, the notes give `k_i = ||z_i||²` on a standardized design and call for an explicit intercept decision and a common-width comparator. The earlier two-component working specification bounds `s` in `[.25, 4]` and motivates a central point mass at zero. The [corrected plan](../native-pilot-overview.tex) provides Mark's marginal update, sampling and maximum-likelihood refit.

The projected family is `g_i(t) = p₀ δ₀(t) + (1 − p₀) N(t; 0, s² k_i)`. Center and scale each non-intercept covariate with its mean and sample SD among that trial's 400 participants. Apply those same constants to the reporting profiles. Include a leading one and use `V = I`, so `k_i = z_iᵀ V z_i = 1 + Σ_j z_ij²`. Both components are centered at zero. The intercept and all slopes are zero under the coefficient spike and belong to the same isotropic block under the slab. This is the explicit intercept choice for a spike at zero in the absolute CATE. The standardized geometry defines the replacement prior. The original CATE prior and posterior still use the native design and coefficient hierarchy.

The data fit `p₀` and `s` once per trial. The comparator uses this exact two-component family and the same estimation settings with `k_i = 1`. It isolates the effect of projecting the slab. The earlier signed continuous and exact-zero three-component fits remain reference comparisons. The projected family is used in Mark's individual marginal update. A single shared switch for the joint outcome model would have a different evidence calculation. The estimated `p₀` here is a mixture weight in a composite marginal fit.

## Update and fit

Let `r_i(t)` be the original marginal posterior density divided by the original induced prior density. For each profile, integrate `r_i(t) N(t; 0, s² k_i)` over the CATE grid and add the weighted atom separately. The normalizer is `p₀ r_i(0) + (1 − p₀) ∫ r_i(t) N(t; 0, s² k_i) dt`. At every iteration use the original `r_i`, draw 64 CATEs from each updated participant marginal, and retain the originating row for each sampled value. Gaussian bin-center draws have squared contribution `t² / k_i`; the posterior atom draws contribute to the spike count.

The pooled-sample maximum-likelihood step sets `p₀` to the atom fraction and `s²` to the mean of `t² / k_i` among the continuous draws, clipped to the specified SD bounds. The scale is unidentified when all draws are atoms. Reuse the fixed randomized offset per profile across iterations. The two starts are `(p₀, s) = (.50, .55)` and `(.20, 1.0)`. Choose the terminal run with the larger participant mean log normalizer. Stop when the range across the last five updates is at most `.002` for the max prior CDF difference and `.00010` for the mean log normalizer. Cap at 240 updates and record the cap. Rescaling the centered slab by positive `sqrt(k_i)` leaves its CDF-distance calculation invariant after a change of variable.

## Paired rerun

Use the 350 native B-SLIM banks from issue #5, IDs 7001 through 7350, and the 20 stored original-posterior-mean nominations per trial. Check the nomination identities against both original records. Each new method reports 95% equal-tailed intervals. Record inclusive coverage, width, rescues, new misses, cap flags, fitted mixture parameters, and trial-bootstrap Monte Carlo intervals. Score the same six methods on each common set of complete trials. Fixture 0 checks the calculation before scoring. The first trial in each scenario is also re-estimated on a finer grid with 256 draws per profile as a numerical sensitivity check.

The nominal Gaussian slab SD bounds, covariance shape and standardization, inclusion of the intercept in the replacement block, starts and stopping rule are explicit choices. They define this projected-prior comparison. See `results/verification.json` for the checks, `results/comparison.csv` for scenario means, and `results/paired_differences.csv` for the paired intervals on differences.
