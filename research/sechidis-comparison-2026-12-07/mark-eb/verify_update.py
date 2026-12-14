"""Check the mixed posterior against analytic and independent native references."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr
from scipy.stats import qmc

from mixture_update import DRAWS_PER_PROFILE, Grid, Prior, fit_prior, gaussian
from native_eb import induced_prior, load_native, native_grid, project_conditionals, split_grid
from run_study import FIRST, HERE, WORK


def conjugate_check():
    obs, se, old_sd = .34, .41, 1.4
    native_variance = 1 / (old_sd**-2 + se**-2)
    native_mean = native_variance * obs / se**2
    edges = np.linspace(-6., 6., 3001)
    points = (edges[:-1] + edges[1:]) / 2
    ratio = gaussian(points, native_mean, np.sqrt(native_variance)) / gaussian(points, 0., old_sd)
    at_zero = gaussian(0., native_mean, np.sqrt(native_variance)) / gaussian(0., 0., old_sd)
    grid = Grid(edges, ratio[None, :], np.array([at_zero]))
    marginal = gaussian(obs, 0., np.hypot(se, old_sd))
    rows = []
    rng = np.random.default_rng(51544)

    for label, atom, weights in (("continuous", False, [.25, .50, .25]),
                                 ("exact_zero", True, [.25, .50, .25]),
                                 ("all_atom", True, [0., 1., 0.])):
        prior = Prior(np.array(weights), np.array([-.8, 0., .9]), np.array([.8, 0. if atom else .2, .5]), atom)
        k = prior.components
        convolved = prior.weights[k] * gaussian(obs, prior.means[k], np.hypot(se, prior.sds[k]))
        post_var = 1 / (se**-2 + prior.sds[k]**-2)
        post_mean = post_var * (obs / se**2 + prior.means[k] / prior.sds[k]**2)
        weighted_atom = prior.weights[1] * gaussian(obs, 0., se) if atom else 0.
        evidence = convolved.sum() + weighted_atom

        def exact_cdf(t, left=False):
            jump = t > 0 if left else t >= 0
            return (convolved @ ndtr((t - post_mean) / np.sqrt(post_var)) + jump * weighted_atom) / evidence

        def quantile(p):
            if exact_cdf(0., left=True) < p <= exact_cdf(0.):
                return 0.
            return brentq(lambda t: exact_cdf(t) - p, -6., 6.)

        probs = [.025, .25, .5, .75, .975]
        truth = np.array([quantile(p) for p in probs])
        posterior = grid.update(prior)
        interval = posterior.quantiles(probs)[0]
        counts, atoms = posterior.sample_counts(rng.random((1, 120000)))
        empirical = [(counts[points <= t].sum() + atoms * (t >= 0)) / (counts.sum() + atoms)
                     for t in [-.5, 0., .5, 1.]]
        checks = {"case": label, "quantile_max_error": float(np.max(np.abs(interval - truth))),
                  "relative_evidence_error": abs(posterior.normalizer[0] * marginal / evidence - 1),
                  "atom_probability_error": abs(posterior.atom_probability[0] - weighted_atom / evidence),
                  "sample_cdf_max_error": max(abs(k - exact_cdf(t)) for k, t in zip(empirical, [-.5, 0., .5, 1.])),
                  "sample_atom_fraction": atoms / (counts.sum() + atoms)}
        assert checks["quantile_max_error"] < 2e-5, checks
        assert checks["relative_evidence_error"] < 1e-8, checks
        assert checks["atom_probability_error"] < 1e-8 and checks["sample_cdf_max_error"] < .008, checks
        rows.append(checks)
    return rows


def independent_ratio(grid, h, means, sds, seed):
    """Direct conditional normal mixture plus an independent prior-scale sample."""
    # One shared outcome variance and independent half-Cauchys per slope.
    u = qmc.Sobol(d=h.size, scramble=True, rng=np.random.default_rng(seed)).random_base2(19)
    sigma2 = .001 / -np.log1p(-u[:, 0])
    scales = np.tan(.5 * np.pi * u[:, 1:])
    var = 100 + sigma2 * (scales**2 @ h[1:]**2)
    inv = 1 / var
    # Taylor coefficients of the Gaussian mixture are cheap to evaluate for all t.
    term = np.sqrt(inv / (2 * np.pi))
    coeff = []
    for k in range(32):
        coeff.append(float(term.mean()))
        term *= -.5 * inv / (k + 1)
    old_prior = np.polynomial.polynomial.polyval(grid.points**2, coeff)
    pdf = np.empty(len(grid.points))
    for sl in (slice(i, i + 96) for i in range(0, len(pdf), 96)):
        pdf[sl] = gaussian(grid.points[sl, None], means, sds).mean(axis=1)

    # The finite symmetric-window density ratio tends to r(0). Compute each
    # window probability by normal CDFs, independently of the ordinates above.
    eps = .0005
    m = np.abs(means)
    post_window = np.mean(ndtr((eps - m) / sds) - ndtr((-eps - m) / sds))
    prior_window = np.mean(2 * ndtr(eps * np.sqrt(inv)) - 1)
    return pdf / old_prior, post_window / prior_window, coeff[0]


def native_check(work):
    d, participants, report, selected, coef, means, cov = load_native(0, work)
    assert d["valid"] and d["native_train_max_error"] < 1e-8
    np.testing.assert_allclose(np.quantile(report @ coef.T, [.025, .975], axis=1).T,
                               d["ordinary"], rtol=0, atol=1e-10)
    contrasts = np.vstack((participants, report[selected]))
    projected = project_conditionals(contrasts, means, cov)
    main, norm_err = native_grid(contrasts, *projected)
    fine, _ = native_grid(contrasts, *projected, step=.004, log_sd_step=.0175)
    main_learn, main_report = split_grid(main, len(participants))
    fine_learn, fine_report = split_grid(fine, len(participants))

    means, sds = projected
    spread = (sds**2).mean(axis=1) + means.var(axis=1)
    train_idx = np.argsort(spread[:400])[[0, 199, 399]]
    report_idx = 400 + np.argsort(spread[400:])[[0, 9, 19]]
    reference_idx = np.r_[train_idx, report_idx]
    ref = [independent_ratio(fine, contrasts[j], means[j], sds[j], 7100 + int(j)) for j in reference_idx]
    ref_ratio, ref_zero, ref_prior_zero = map(np.array, zip(*ref))
    ref_grid = Grid(fine.edges, ref_ratio, ref_zero)
    base_grid = Grid(main.edges, main.ratio[reference_idx], main.ratio_zero[reference_idx])
    atom_log_ratio_error = float(np.max(np.abs(np.log(base_grid.ratio_zero / ref_zero))))
    f_prior_zero = induced_prior(contrasts[reference_idx], np.array([0.]))[:, 0]
    prior_error = float(np.max(np.abs(f_prior_zero / ref_prior_zero - 1)))
    assert atom_log_ratio_error < 2e-4 and prior_error < 1e-4, (atom_log_ratio_error, prior_error)
    intercept_only = np.array([[1., 0., 0.]])
    test_x = np.linspace(-30., 30., 100)
    np.testing.assert_allclose(induced_prior(intercept_only, test_x)[0], gaussian(test_x, 0., 10.), rtol=1e-9)
    np.testing.assert_allclose(induced_prior(contrasts[reference_idx], test_x),
                               induced_prior(contrasts[reference_idx], test_x, order=96), rtol=1e-7)

    # Verify a genuinely mixed atom case even if a learned prior discards its atom.
    fixed = Prior(np.array([.2, .6, .2]), np.array([-.6, 0., 1.4]), np.array([.45, 0., .55]), True)
    base_post, ref_post = base_grid.update(fixed), ref_grid.update(fixed)
    endpoint_error = float(np.max(np.abs(base_post.quantiles([.025, .975]) - ref_post.quantiles([.025, .975]))))
    log_z_error = float(np.max(np.abs(np.log(base_post.normalizer / ref_post.normalizer))))
    atom_error = float(np.max(np.abs(base_post.atom_probability - ref_post.atom_probability)))
    assert endpoint_error < .004 and log_z_error < .005 and atom_error < .003, (endpoint_error, log_z_error, atom_error)
    uniforms = (np.arange(32768) + .316) / 32768
    _, atoms, _ = base_post.invert(uniforms)
    sampler_error = float(np.max(np.abs(atoms.mean(axis=1) - base_post.atom_probability)))
    assert sampler_error <= 1 / len(uniforms), sampler_error

    fits = {}
    for method, atom in (("continuous", False), ("exact_zero", True)):
        base_prior, baseline = fit_prior(main_learn, atom, 5150000)
        sampled_prior, sampled = fit_prior(main_learn, atom, 8335710, draws=4 * DRAWS_PER_PROFILE)
        fine_prior, refined = fit_prior(fine_learn, atom, 8335710, draws=4 * DRAWS_PER_PROFILE)
        assert baseline["starts"][baseline["winner"]]["converged"], method
        base_bounds = main_report.update(base_prior).quantiles([.025, .975])
        sampled_bounds = main_report.update(sampled_prior).quantiles([.025, .975])
        fine_bounds = fine_report.update(fine_prior).quantiles([.025, .975])
        for check in (baseline, sampled, refined):
            for run in check["starts"]:
                assert len(run["trace"]) == run["iterations"] + 1
        fits[method] = {
            "baseline": baseline, "more_draws": sampled, "more_draws_finer_grid": refined,
            "sample_sensitivity_max_endpoint": float(np.max(np.abs(base_bounds - sampled_bounds))),
            "grid_sensitivity_max_endpoint": float(np.max(np.abs(sampled_bounds - fine_bounds))),
            "combined_max_endpoint": float(np.max(np.abs(base_bounds - fine_bounds))),
            "fixed_prior_fine_grid_max_endpoint": float(np.max(np.abs(
                base_bounds - fine_report.update(base_prior).quantiles([.025, .975])))),
        }
    return {"id": 0, "scenario": d["scenario"], "participants": len(participants),
            "native_prediction_error": d["native_train_max_error"], "mcmc": d["diagnostics"],
            "density_normalization_error": norm_err, "native_reference_profiles": reference_idx.tolist(),
            "prior_at_zero_relative_error": prior_error, "atom_evidence_log_ratio_error": atom_log_ratio_error,
            "fixed_atom_log_normalizer_error": log_z_error, "fixed_atom_probability_error": atom_error,
            "fixed_atom_endpoint_error": endpoint_error, "fixed_atom_sampling_error": sampler_error, "fits": fits}


def fresh_sensitivity(job):
    trial, work = job
    primary = json.loads((work / f"eb-{trial:03}.json").read_bytes())
    d, participants, report, selected, _, means, cov = load_native(trial, work)
    contrasts = np.vstack((participants, report[selected]))
    fine, _ = native_grid(contrasts, *project_conditionals(contrasts, means, cov), step=.004, log_sd_step=.0175)
    learning, reporting = split_grid(fine, len(participants))
    truth = np.array(primary["truth"])
    rows = []
    for method, atom in (("continuous", False), ("exact_zero", True)):
        fitted = primary["diagnostics"]["fits"].get(method, {})
        if "winner" not in fitted:
            rows.append({"trial": trial, "scenario": d["scenario"], "method": method,
                         "error": fitted.get("error", "Missing primary fit")})
            continue
        initial = fitted["starts"][fitted["winner"]]["trace"][-1]
        fixed_prior = Prior(np.array(initial["weights"]), np.array(initial["means"]), np.array(initial["sds"]), atom)
        primary_bounds = np.array(primary["intervals"][method])
        fixed_bounds = reporting.update(fixed_prior).quantiles([.025, .975])
        prior, fit = fit_prior(learning, atom, 5188000 + trial, draws=4 * DRAWS_PER_PROFILE)
        refined_bounds = reporting.update(prior).quantiles([.025, .975])
        primary_miss = (truth < primary_bounds[:, 0]) | (truth > primary_bounds[:, 1])
        refined_miss = (truth < refined_bounds[:, 0]) | (truth > refined_bounds[:, 1])
        rows.append({"trial": trial, "scenario": d["scenario"], "method": method,
                     "fixed_prior_max_endpoint_shift": float(np.max(np.abs(fixed_bounds - primary_bounds))),
                     "refitted_max_endpoint_shift": float(np.max(np.abs(refined_bounds - primary_bounds))),
                     "refitted_median_abs_endpoint_shift": float(np.median(np.abs(refined_bounds - primary_bounds))),
                     "coverage_status_changes": int((refined_miss != primary_miss).sum()),
                     "primary_prior": fixed_prior.record(), "refined_fit": fit})
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, default=WORK)
    parser.add_argument("--fresh-sensitivity", action="store_true", help="Refit the first trial in each scenario")
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    results = HERE / "results"
    results.mkdir(exist_ok=True)
    if args.fresh_sensitivity:
        for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
            os.environ[name] = "1"
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            items = list(pool.map(fresh_sensitivity, ((i, args.work.resolve()) for i in range(FIRST, FIRST + 7))))
        (results / "fresh_sensitivity.json").write_text(json.dumps(sum(items, []), allow_nan=False))
        print("Completed finer-grid, higher-draw refits for the first trial in each scenario.")
    else:
        checks = {"analytic": conjugate_check(), "native": native_check(args.work.resolve())}
        (results / "numerical_verification.json").write_text(json.dumps(checks, indent=2, allow_nan=False))
        print("Passed analytic and native references.")
        for method, fit in checks["native"]["fits"].items():
            print(method, {k: round(v, 6) for k, v in fit.items() if isinstance(v, float)})
