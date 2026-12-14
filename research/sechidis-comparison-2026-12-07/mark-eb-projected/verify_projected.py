"""Verify the sketch geometry, atom normalizer, sampled M-step and native numerics."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ndtr, ndtri
from scipy.stats import norm

from projected_update import (HERE, MAX_SD, MIN_SD, NATIVE_WORK, NEW_METHODS, PROTOCOL,
                              Grid, Projection, SpikeSlab, fit_sample, load_panel,
                              native_grid, projected_geometry, split_grid, two_methods)
from mixture_update import Prior
from verify_update import independent_ratio


def check_geometry():
    train = np.column_stack((np.ones(12), np.arange(12), np.r_[np.zeros(10), 1., 1.]))
    reported = np.array([[1., 5., 0.], [1., 5., 1.]])
    k, center, sd = projected_geometry(train, reported)
    z = np.column_stack((np.ones(14), (np.vstack((train, reported))[:, 1:] - center) / sd))
    np.testing.assert_allclose(k, np.diag(z @ z.T), rtol=0, atol=1e-13)
    np.testing.assert_allclose(k[:12].mean(), 1 + 2 * 11 / 12, rtol=0, atol=1e-13)
    assert k[-1] > k[-2] >= 1
    b = np.random.default_rng(5157).normal(size=(3, 250000)) * .7
    relative_error = float(np.max(np.abs((z @ b).var(axis=1) / (.7**2 * k) - 1)))
    assert relative_error < .015, relative_error
    return {"reported_k": k[-2:].tolist(), "coefficient_projection_variance_relative_error": relative_error}


def exact_reference(obs, se, old_evidence, multipliers, params, levels):
    sd2 = params.slab_sd**2 * multipliers
    alone = (1 - params.spike_weight) * norm.pdf(obs, scale=np.sqrt(sd2 + se**2))
    atom = params.spike_weight * norm.pdf(obs, scale=se)
    evidence = alone + atom
    atom_probability = atom / evidence
    v = 1 / (1 / sd2 + 1 / se**2)
    mu = v * obs / se**2
    left = (1 - atom_probability) * ndtr(-mu / np.sqrt(v))
    quantiles = np.zeros((len(obs), len(levels)))
    for i, p in enumerate(atom_probability):
        below = levels <= left[i]
        above = levels > left[i] + p
        quantiles[i, below] = mu[i] + np.sqrt(v[i]) * ndtri(levels[below] / (1 - p))
        quantiles[i, above] = mu[i] + np.sqrt(v[i]) * ndtri((levels[above] - p) / (1 - p))
    return evidence / old_evidence, atom_probability, quantiles


def check_update():
    obs = np.array([-.41, .32, 1.57])
    se = np.array([.22, .39, .38])
    k = np.array([1.2, 2.5, 19.])
    edges = np.linspace(-12, 12, 12001)
    points = (edges[:-1] + edges[1:]) / 2
    old_evidence = norm.pdf(obs, scale=np.hypot(se, 1.4))
    ratio = norm.pdf(obs[:, None], loc=points[None, :], scale=se[:, None]) / old_evidence[:, None]
    ratio0 = norm.pdf(obs, scale=se) / old_evidence
    grid = Grid(edges, ratio, ratio0)
    results = []
    levels = np.array([.025, .25, .5, .75, .975])
    for p in (0., .45, 1.):
        params = SpikeSlab(p, .63)
        post = Projection(grid, k).update(params)
        norm_z, atom, quantiles = exact_reference(obs, se, old_evidence, k, params, levels)
        np.testing.assert_allclose(post.normalizer, norm_z, rtol=1e-10)
        np.testing.assert_allclose(post.atom_probability, atom, rtol=0, atol=1e-10)
        np.testing.assert_allclose(post.quantiles(levels), quantiles, rtol=0, atol=1e-5)
        bins, atoms, _ = post.invert((np.arange(32768) + .372) / 32768)
        draw_quantiles = np.quantile(np.where(atoms, 0., points[bins]), levels, axis=1).T
        np.testing.assert_allclose(draw_quantiles, quantiles, rtol=0, atol=.0025)
        sampling_error = float(np.max(np.abs(atoms.mean(axis=1) - atom)))
        assert sampling_error <= 1 / 32768
        results.append({"spike_weight": p, "max_relative_normalizer_error": float(np.max(np.abs(post.normalizer / norm_z - 1))),
                        "max_atom_probability_error": float(np.max(np.abs(post.atom_probability - atom))),
                        "max_exact_quantile_error": float(np.max(np.abs(post.quantiles(levels) - quantiles))),
                        "max_sampling_probability_error": sampling_error})

    current = SpikeSlab(.4, .7)
    common = Projection(grid, np.ones(3)).update(current)
    legacy = grid.update(Prior(np.array([0., .4, .6]), np.zeros(3), np.array([1., 0., .7]), True))
    np.testing.assert_allclose(common.normalizer, legacy.normalizer, rtol=1e-12)
    np.testing.assert_allclose(common.quantiles(levels), legacy.quantiles(levels), rtol=0, atol=1e-12)
    return results


def check_refit():
    u = np.array([[0., .4, .8, 1.1], [1.1, 1.7, 2.1, 0.], [2.4, 0., 0., 1.8]])
    k = np.array([1.25, 2., 12.])[:, None]
    atoms = u == 0
    initial = SpikeSlab(.50, 1.)
    fitted = fit_sample(u**2 / k, atoms, initial)

    def nll(log_sd):
        return -float(norm.logpdf(u, scale=np.exp(log_sd) * np.sqrt(k))[~atoms].sum())

    direct = minimize_scalar(nll, bounds=(np.log(MIN_SD), np.log(MAX_SD)), method="bounded",
                             options={"xatol": 1e-11})
    assert direct.success and abs(fitted.slab_sd - np.exp(direct.x)) < 1e-7
    assert fitted.spike_weight == atoms.mean()
    pure = fit_sample(u**2 / k, np.ones_like(atoms), initial)
    assert pure == SpikeSlab(1., initial.slab_sd)
    at_floor = fit_sample(.001 * u**2 / k, atoms, initial)
    assert at_floor.slab_sd == MIN_SD
    return {"fitted_p0": fitted.spike_weight, "fitted_sd": fitted.slab_sd,
            "independent_optimum_sd": float(np.exp(direct.x))}


def direct_composite(projection):
    """Independent numerical maximization of the composite evidence for diagnosis."""
    point = projection.grid.ratio_zero

    def profile(log_sd):
        slab = projection.slab_cumulative(float(np.exp(log_sd)))[:, -1]
        scale = np.maximum(point, slab)
        a, b = point / scale, slab / scale

        def slope(p):
            return float(np.mean((a - b) / np.maximum(p * a + (1 - p) * b, 1e-300)))

        p = 0. if slope(0.) <= 0 else (1. if slope(1.) >= 0 else brentq(slope, 0., 1.))
        objective = float(np.mean(np.log(np.maximum(p * a + (1 - p) * b, 1e-300)) + np.log(scale)))
        return objective, p, float(np.exp(log_sd))

    search = np.linspace(np.log(MIN_SD), np.log(MAX_SD), 41)
    candidates = [profile(s) for s in search]
    nodes = [r[0] for r in candidates]
    for j in range(1, len(search) - 1):
        if nodes[j] >= max(nodes[j - 1], nodes[j + 1]) and nodes[j] > min(nodes[j - 1], nodes[j + 1]):
            result = minimize_scalar(lambda x: -profile(x)[0], bounds=(search[j - 1], search[j + 1]),
                                     method="bounded", options={"xatol": 1e-7})
            candidates.append(profile(result.x))
    value, weight, sd = max(candidates, key=lambda x: x[0])
    return {"log_evidence": value, "spike_weight": weight, "slab_sd": sd}


def check_native(work):
    trial = 0
    d, selected, h, k, center, sd, conditionals = load_panel(trial, work)
    assert d["valid"] and d["native_train_max_error"] < 1e-8
    assert len(selected) == 20 and len(k) == 420
    np.testing.assert_allclose(k, 1 + np.sum(((h[:, 1:] - center) / sd)**2, axis=1), rtol=0, atol=2e-14)
    ordinary_grid, norm_error = native_grid(h, *conditionals)
    refined_grid, _ = native_grid(h, *conditionals, step=.004, log_sd_step=.0175)

    profiles = np.r_[np.argmin(k[:400]), np.argmax(k[:400]), 400 + np.argsort(k[400:])[[0, 9, 19]]]
    mean, spread = conditionals
    rows = [independent_ratio(refined_grid, h[i], mean[i], spread[i], 7250 + int(i)) for i in profiles]
    ratio, ratio_zero, _ = map(np.array, zip(*rows))
    reference = Projection(Grid(refined_grid.edges, ratio, ratio_zero), k[profiles])
    main = Projection(Grid(ordinary_grid.edges, ordinary_grid.ratio[profiles], ordinary_grid.ratio_zero[profiles]),
                      k[profiles])
    fixed = SpikeSlab(.6, .48)
    actual, expected = main.update(fixed), reference.update(fixed)
    endpoint_error = float(np.max(np.abs(actual.quantiles([.025, .975]) - expected.quantiles([.025, .975]))))
    log_z_error = float(np.max(np.abs(np.log(actual.normalizer / expected.normalizer))))
    atom_error = float(np.max(np.abs(actual.atom_probability - expected.atom_probability)))
    assert endpoint_error < .004 and log_z_error < .005 and atom_error < .003

    base_fits, base_bounds = two_methods(ordinary_grid, k, trial)
    more_fits, more_bounds = two_methods(refined_grid, k, trial, draws=256, seed=8480500)
    learning, _ = split_grid(ordinary_grid, 400)
    diagnostics = {}
    for method, multiplier in zip(NEW_METHODS, (k[:400], np.ones(400))):
        fit = base_fits[method]
        best = fit["starts"][fit["winner"]]
        direct = direct_composite(Projection(learning, multiplier))
        gap = direct["log_evidence"] - best["trace"][-1]["log_evidence"]
        assert abs(gap) < .003, (method, gap)
        diagnostics[method] = {
            "baseline": fit, "higher_draw_refit": more_fits[method], "direct_evidence_optimum": direct,
            "mean_log_evidence_gap": gap,
            "refit_max_endpoint_shift": float(np.max(np.abs(np.array(base_bounds[method]) - more_bounds[method]))),
        }
    rare = h[:400, -1].astype(bool)
    return {"trial": trial, "prediction_check_error": d["native_train_max_error"], "old_grid_mass_error": norm_error,
            "training_k_median_by_rare": [float(np.median(k[:400][~rare])), float(np.median(k[:400][rare]))],
            "reference_profiles_zero_based": profiles.tolist(), "fixed_prior_max_endpoint_error": endpoint_error,
            "fixed_prior_max_log_normalizer_error": log_z_error, "fixed_prior_max_atom_probability_error": atom_error,
            "fits": diagnostics}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native-work", type=Path, default=NATIVE_WORK)
    args = parser.parse_args()
    result = {"protocol": PROTOCOL, "geometry": check_geometry(), "analytic": check_update(),
              "pooled_likelihood": check_refit(), "native": check_native(args.native_work)}
    output = HERE / "results"
    output.mkdir(exist_ok=True)
    (output / "verification.json").write_text(json.dumps(result, indent=2, allow_nan=False))
    checks = result["native"]
    print("Passed coefficient projection, analytic updates, profile-specific ML refit and native fixture.")
    print("Native median k, common and rare:", checks["training_k_median_by_rare"])
    print("Independent native endpoint and atom-probability errors:", checks["fixed_prior_max_endpoint_error"],
          checks["fixed_prior_max_atom_probability_error"])
    for method, fit in checks["fits"].items():
        print(method, "composite gap", fit["mean_log_evidence_gap"], "refit endpoint shift", fit["refit_max_endpoint_shift"])


if __name__ == "__main__":
    main()
