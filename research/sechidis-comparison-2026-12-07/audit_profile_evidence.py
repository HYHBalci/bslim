"""Paired diagnostic of empirical-Bayes CATE intervals on a rank-three surface.

From project root: python research/sechidis-comparison-2026-12-07/audit_profile_evidence.py
Add --seed 711409 to repeat the locked comparisons with independent noise.
Use --seed 711781 for the later, predeclared design-based fallback experiment.
Only that third bank includes this extra procedure.
Requires Python 3.10+ and NumPy. Rewrites the accompanying diagnostic JSON.
This deliberately tractable Gaussian experiment does not use native B-SLIM.
"""
import argparse
import json
from math import erfc, sqrt
from pathlib import Path
from statistics import NormalDist

import numpy as np


TRIALS = 800
SEED = 710203
NARROW_SD = 0.1
SLAB_SDS = np.geomspace(0.25, 4.0, 21)  # finite, prespecified candidate family
Z95 = NormalDist().inv_cdf(0.975)
ERFC = np.frompyfunc(erfc, 1, 1)
SCENARIOS = {
    "exact_null": [0, 0, 0],
    "weak_constant": [0.22, 0, 0],
    "smooth_positive": [0.85, 0.6, 0],
    "rare_strong": [0.05, 0.15, 1.7],
}


def normal_cdf(x):
    return 0.5 * ERFC(-x / sqrt(2)).astype(float)


def normal_log_kernel(x, variance):
    return -0.5 * (np.log(variance) + x**2 / variance)


def fit_mixture(u, noise, slab_sds=SLAB_SDS):
    """Profile over p for each slab SD, then maximize over the locked SD grid.

    Each input row is one independent trial; columns are the target profiles.
    Their equal shares apply to the objective; within-trial profiles are dependent.
    """
    narrow_log = normal_log_kernel(u, noise + NARROW_SD**2)
    best = np.full(len(u), -np.inf)
    fitted_p = np.zeros(len(u))
    fitted_sd = np.zeros(len(u))
    for sd in slab_sds:
        wide_log = normal_log_kernel(u, noise + sd**2)
        rel = np.exp(np.clip(narrow_log - wide_log, -300, 300))
        # Sum of (L_narrow-L_wide)/((1-p)L_wide+pL_narrow) decreases with p.
        # Bisection is safe at an interior iterate, including near boundary optima.
        lo, hi = np.zeros(len(u)), np.ones(len(u))
        for _ in range(19):
            p = (lo + hi) / 2
            derivative = ((rel - 1) / ((1 - p[:, None]) + p[:, None] * rel)).mean(axis=1)
            lo = np.where(derivative > 0, p, lo)
            hi = np.where(derivative > 0, hi, p)
        p = (lo + hi) / 2
        p[rel.mean(axis=1) <= 1] = 0
        p[(1 / rel).mean(axis=1) <= 1] = 1
        log_objective = (wide_log + np.log((1 - p[:, None]) + p[:, None] * rel)).mean(axis=1)
        improve = log_objective > best
        best[improve], fitted_p[improve], fitted_sd[improve] = (
            log_objective[improve], p[improve], sd
        )
    # s has no interpretation for a fitted all-spike mixture.
    return fitted_p, fitted_sd


def mixture_components(u, noise, p, sd):
    narrow_log = normal_log_kernel(u, noise + NARROW_SD**2)
    wide_var = sd[:, None]**2
    wide_log = normal_log_kernel(u, noise + wide_var)
    rel = np.exp(np.clip(narrow_log - wide_log, -300, 300))
    narrow_prob = p[:, None] * rel / (1 - p[:, None] + p[:, None] * rel)
    k0, k1 = NARROW_SD**2 / (NARROW_SD**2 + noise), wide_var / (wide_var + noise)
    return [(narrow_prob, k0 * u, np.broadcast_to(np.sqrt(k0 * noise), u.shape)),
            (1 - narrow_prob, k1 * u, np.sqrt(k1 * noise))]


def signed_components(u, noise):
    """Maximize a prespecified three-shape composite likelihood on its simplex.

    For each fixed negative weight, optimize the share of the remainder assigned
    to zero. The profiled objective in the negative weight is concave because the
    log likelihood is jointly concave over the simplex. Both updates bisect a
    derivative; the envelope derivative accounts for the moving remaining mass.
    """
    priors = [(-1, 0.75), (0, NARROW_SD), (1, 0.75)]
    logs = np.array([normal_log_kernel(u - mu, noise + sd**2) for mu, sd in priors])
    a, b, c = np.exp(np.clip(logs - logs.max(axis=0), -300, 0))

    def residual_share(neg):
        lo, hi = np.zeros_like(neg), np.ones_like(neg)
        for _ in range(23):
            mid = (lo + hi) / 2
            rest = mid[:, None] * b + (1 - mid[:, None]) * c
            marginal = neg[:, None] * a + (1 - neg[:, None]) * rest
            positive = ((b - c) / marginal).mean(axis=1) > 0
            lo, hi = np.where(positive, mid, lo), np.where(positive, hi, mid)
        return np.where(lo == 0, 0, np.where(hi == 1, 1, (lo + hi) / 2))

    lo, hi = np.zeros(len(u)), np.ones(len(u))
    for _ in range(23):
        neg = (lo + hi) / 2
        h = residual_share(neg)
        rest = h[:, None] * b + (1 - h[:, None]) * c
        marginal = neg[:, None] * a + (1 - neg[:, None]) * rest
        positive = ((a - rest) / marginal).mean(axis=1) > 0
        lo, hi = np.where(positive, neg, lo), np.where(positive, hi, neg)
    neg = np.where(lo == 0, 0, np.where(hi == 1, 1, (lo + hi) / 2))
    h = residual_share(neg)
    weights = np.array([neg, (1 - neg) * h, (1 - neg) * (1 - h)])
    evidence = np.array([a, b, c])
    marginal = (weights[:, :, None] * evidence).sum(axis=0)
    probabilities = weights[:, :, None] * evidence / marginal
    # For a concave simplex objective, this duality gap bounds suboptimality.
    gap = (evidence / marginal).mean(axis=2).max(axis=0) - 1
    assert gap.max() < 1e-3, gap.max()
    components = []
    for p, (mu, sd) in zip(probabilities, priors):
        k = sd**2 / (sd**2 + noise)
        components.append((p, k * u + (1 - k) * mu, np.broadcast_to(np.sqrt(k * noise), u.shape)))
    return components, float(gap.max())


def mixture_cdf(x, components):
    return sum(p * normal_cdf((x - m) / sd) for p, m, sd in components)


def mixture_width(components):
    endpoints = []
    for q, z in [(0.025, -Z95), (0.975, Z95)]:
        component_endpoints = [m + z * sd for _, m, sd in components]
        lo, hi = np.min(component_endpoints, axis=0), np.max(component_endpoints, axis=0)
        for _ in range(28):
            mid = (lo + hi) / 2
            below = mixture_cdf(mid, components) < q
            lo, hi = np.where(below, mid, lo), np.where(below, hi, mid)
        endpoints.append((lo + hi) / 2)
    return endpoints[1] - endpoints[0]


def mean_and_se(values):
    return {"estimate": float(np.mean(values)), "trial_mcse": float(np.std(values, ddof=1) / np.sqrt(len(values)))}


def summarize(miss, width, base_miss, base_width, rare_mask, full_miss):
    fcr = miss.mean(axis=1)
    n_rare = rare_mask.sum(axis=1)
    rare_misses = (miss & rare_mask).sum(axis=1)
    results = {
        "selected_FCR": mean_and_se(fcr),
        "whole_panel_miss_fraction": mean_and_se(full_miss.mean(axis=1)),
        "width_on_selected": mean_and_se(width.mean(axis=1)),
        "paired_delta_FCR": mean_and_se(fcr - base_miss.mean(axis=1)),
        "paired_delta_width": mean_and_se((width - base_width).mean(axis=1)),
        "paired_rescue_fraction": mean_and_se((base_miss & ~miss).mean(axis=1)),
        "paired_new_miss_fraction": mean_and_se((~base_miss & miss).mean(axis=1)),
        "selected_rare_total": int(n_rare.sum()),
    }
    if n_rare.sum():
        risk = rare_misses.sum() / n_rare.sum()
        # Ratio of sums; the trial is the sampling unit also for this subgroup.
        influence = (rare_misses - risk * n_rare) / n_rare.mean()
        results["miss_given_selected_rare"] = {"estimate": float(risk), "trial_mcse": mean_and_se(influence)["trial_mcse"]}
        paired_count = rare_misses - (base_miss & rare_mask).sum(axis=1)
        delta = paired_count.sum() / n_rare.sum()
        delta_influence = (paired_count - delta * n_rare) / n_rare.mean()
        results["paired_delta_rare_miss"] = {"estimate": float(delta), "trial_mcse": mean_and_se(delta_influence)["trial_mcse"]}
    return results


def check_direct_refit(z, prior, v_old, v_post, rng):
    """Validate using fresh 100-d outcome evidence and a direct 3-coefficient refit."""
    y = rng.normal(size=len(z))
    prior_predictive = 2 * np.eye(len(z)) + z @ prior @ z.T
    old_cov = np.linalg.inv(np.linalg.inv(prior) + z.T @ z / 2)
    m_old = z @ old_cov @ z.T @ y / 2

    def log_evidence(cov):
        return -0.5 * (np.linalg.slogdet(cov)[1] + y @ np.linalg.solve(cov, y))

    baseline = log_evidence(prior_predictive)
    max_error = 0
    for j in [0, 50, 97]:
        v, vp = v_old[j], v_post[j]
        u, noise = m_old[j] * v / (v - vp), vp * v / (v - vp)
        h = prior @ z[j] / v
        for sd in [NARROW_SD, 1, 4]:
            w = sd**2
            replaced = prior + (w - v) * np.outer(h, h)
            refit_cov = np.linalg.inv(np.linalg.inv(replaced) + z.T @ z / 2)
            exact_log_b = log_evidence(2 * np.eye(len(z)) + z @ replaced @ z.T) - baseline
            approx_log_b = normal_log_kernel(u, noise + w) - normal_log_kernel(u, noise + v)
            density_error = abs(exact_log_b - approx_log_b)
            mean_error = abs(z[j] @ refit_cov @ z.T @ y / 2 - u * w / (noise + w))
            variance_error = abs(z[j] @ refit_cov @ z[j] - noise * w / (noise + w))
            max_error = max(max_error, density_error, mean_error, variance_error)
    assert max_error < 1e-8
    return float(max_error)


def main(seed):
    # One randomized treatment-control pair with matched covariates per profile.
    # The pair difference cancels the shared prognosis and has known variance two.
    x = np.r_[np.linspace(-1, 1, 95), np.linspace(-0.8, 0.8, 5)]
    rare = np.arange(100) >= 95
    z = np.column_stack([np.ones(len(x)), x, rare])
    prior = 4 * np.eye(z.shape[1])
    posterior = np.linalg.inv(np.linalg.inv(prior) + z.T @ z / 2)
    v_old, v_post = (np.sum((z @ cov) * z, axis=1) for cov in [prior, posterior])
    noise = v_old * v_post / (v_old - v_post)
    rng = np.random.default_rng(seed)
    check = check_direct_refit(z, prior, v_old, v_post, rng)
    errors = rng.normal(0, sqrt(2), (TRIALS, len(z)))  # common random numbers across truths
    result = {
        "design": "100 matched pairs, 95 common + 5 rare distinct equal-weight profiles; 3 Gaussian coefficients with prior covariance 4I; known pair-difference noise variance 2",
        "trials_per_truth": TRIALS, "seed": seed, "coefficient_truths": SCENARIOS,
        "slab_sd_grid": list(SLAB_SDS), "narrow_sd": NARROW_SD,
        "signed_components_mean_sd": [[-1, 0.75], [0, 0.1], [1, 0.75]],
        "weights_only_slab_sd": 1.0, "floor_variant_minimum_slab_weight": 0.2,
        "max_direct_check_error": check, "results": {}
    }
    fallback_seed = 711781
    if seed == fallback_seed:
        result["additional_rule"] = {
            "motivation": "Proposed after reviewing the development and replication banks; fixed before opening this third noise bank.",
            "minimum_pairs_by_known_C_stratum": 10,
            "action": "Use original endpoints in any predefined C stratum with <10 pairs, capped weights-only intervals elsewhere, same original top 20.",
        }
        stratum_pairs = np.bincount(rare.astype(int))
        fallback = stratum_pairs[rare.astype(int)] < 10
    for scenario, beta in SCENARIOS.items():
        truth = z @ beta
        y = truth + errors
        old = (y @ z @ posterior / 2) @ z.T
        selected = np.argsort(-old, axis=1, kind="stable")[:, :20]
        pick = lambda a: np.take_along_axis(np.broadcast_to(a, old.shape), selected, axis=1)
        base_full = np.abs(truth - old) > Z95 * np.sqrt(v_post)
        base_miss, base_width, rare_selected = pick(base_full), pick(2 * Z95 * np.sqrt(v_post)), pick(rare)
        rows = {"original": summarize(base_miss, base_width, base_miss, base_width, rare_selected, base_full)}
        u = old * v_old / (v_old - v_post)
        fitted_p, fitted_sd = fit_mixture(u, noise)
        fitted_p_only, unit_sd = fit_mixture(u, noise, [1.0])
        signed, gap = signed_components(u, noise)
        for method, components in [
            ("fixed_mixture", mixture_components(u, noise, np.full(TRIALS, 0.5), np.ones(TRIALS))),
            ("learned_mixture", mixture_components(u, noise, fitted_p, fitted_sd)),
            ("weights_only", mixture_components(u, noise, fitted_p_only, unit_sd)),
            ("weights_only_floor", mixture_components(u, noise, np.minimum(fitted_p_only, 0.8), unit_sd)),
            ("learned_signed", signed),
        ]:
            cdf = mixture_cdf(truth, components)
            full_miss = (cdf < 0.025) | (cdf > 0.975)
            width = mixture_width([tuple(pick(item) for item in component) for component in components])
            rows[method] = summarize(pick(full_miss), width, base_miss, base_width, rare_selected, full_miss)
            if seed == fallback_seed and method == "weights_only_floor":
                selected_fallback = pick(fallback)
                mixed_full = np.where(fallback, base_full, full_miss)
                mixed_width = np.where(selected_fallback, base_width, width)
                mixed_selected = pick(mixed_full)
                fallback_row = summarize(mixed_selected, mixed_width, base_miss, base_width, rare_selected, mixed_full)
                reverted = selected_fallback.mean(axis=1)
                fallback_row["fraction_reverted"] = mean_and_se(reverted)
                fallback_row["fraction_reverted_per_trial"] = reverted.tolist()
                for row, misses in [(rows["original"], base_miss), (fallback_row, mixed_selected)]:
                    denominator = (~rare_selected).sum(axis=1)
                    numerator = (misses & ~rare_selected).sum(axis=1)
                    common_risk = numerator.sum() / denominator.sum()
                    influence = (numerator - common_risk * denominator) / denominator.mean()
                    row["miss_given_selected_common"] = {
                        "estimate": float(common_risk),
                        "trial_mcse": mean_and_se(influence)["trial_mcse"],
                    }
                rows["weights_only_floor_sparse_stratum_fallback"] = fallback_row
        rows["fit"] = {"mean_p": float(fitted_p.mean()), "p_equals_one": float(np.mean(fitted_p == 1)),
                       "p_equals_zero": float(np.mean(fitted_p == 0)),
                       "signed_max_composite_optimality_gap": gap}
        result["results"][scenario] = rows
        print(scenario, [(name, round(stats["selected_FCR"]["estimate"], 4),
                           round(stats["width_on_selected"]["estimate"], 4))
                          for name, stats in rows.items() if name != "fit"])
    filename = {SEED: "audit_profile_evidence.json", 711409: "audit_profile_evidence_replication.json",
                fallback_seed: "audit_profile_evidence_fallback.json"}[seed]
    path = Path(__file__).with_name(filename)
    path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("Independent log evidence / posterior moment check, max discrepancy:", check)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=SEED, choices=[SEED, 711409, 711781])
    main(parser.parse_args().seed)
