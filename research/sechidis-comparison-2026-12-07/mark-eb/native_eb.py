"""Reconstruct the native marginal prior ratios and score the shared nominations."""

from functools import lru_cache
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import erfcx, roots_legendre

from mixture_update import DRAWS_PER_PROFILE, Grid, fit_prior, gaussian

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "native-pilot"))
from score_trials import post_density, read_trial


PIN = "5ea43eeffcbd8efc387eb485b71f88f854be5e59"
GRID_STEP = .008
LOG_SD_STEP = .035
METHODS = ("ordinary", "continuous", "exact_zero", "tolerance")


@lru_cache(maxsize=4)
def legendre(order, left, right):
    nodes, weights = roots_legendre(order)
    half = (right - left) / 2
    return left + half * (1 + nodes), half * weights


def induced_prior(contrasts, points, order=64):
    """Fourier inversion after integrating the half-Cauchys analytically."""
    # t | sigma, lambda ~ N(0, 100 + sigma^2 sum((x_j lambda_j)^2)).
    # E = .001/sigma^2 ~ Exp(1). Integrate over log(E) for the narrow tail near E=0.
    log_e, e_weights = legendre(order, -32., 4.6)
    e_weights = e_weights * np.exp(log_e - np.exp(log_e))
    e_weights /= e_weights.sum()
    # Scaled frequency v = 10*u. The intercept supplies the exp(-v^2/2) factor.
    v, v_weights = legendre(order, 0., 12.)
    scales = np.sqrt(.001 / (2 * np.exp(log_e)))[:, None] * v / 10
    charfun = np.ones((len(contrasts), len(log_e), len(v)))
    for column in np.abs(contrasts[:, 1:]).T:
        charfun *= erfcx(column[:, None, None] * scales)
    weighted = (e_weights @ charfun) * (v_weights * np.exp(-v**2 / 2) / (10 * np.pi))
    density = weighted @ np.cos(np.outer(v / 10, points))
    if not np.all(np.isfinite(density) & (density > 0)):
        raise ArithmeticError("Invalid induced native prior ordinates")
    return density


def project_conditionals(contrasts, coef_means, coef_cov):
    means = contrasts @ coef_means.T
    outer = (contrasts[:, :, None] * contrasts[:, None, :]).reshape(len(contrasts), -1)
    variances = outer @ coef_cov.reshape(len(coef_cov), -1).T
    if np.any(variances <= 0) or not np.isfinite(variances).all():
        raise ArithmeticError("Invalid native conditional variances")
    return means, np.sqrt(variances)


def native_grid(contrasts, means, sds, step=GRID_STEP, log_sd_step=LOG_SD_STEP):
    span = max(4., np.max(np.abs(means) + 16 * sds))
    half = int(np.ceil(span / step)) + 2
    edges = np.arange(-half, half + 1) * step
    if edges[-1] > 30:
        raise ArithmeticError("Extend and independently validate the numerical CATE domain")
    points = edges[:-1] + step / 2
    prior = induced_prior(contrasts, np.r_[points, 0.])
    post = np.zeros((len(contrasts), len(points)))
    for i, (mu, sd) in enumerate(zip(means, sds)):
        locations, density = post_density(mu - step / 2, sd, step, log_sd_step)
        post[i, np.rint(locations / step).astype(np.intp) + half] = density
    normalization_error = float(np.max(np.abs(post.sum(axis=1) * step - 1)))
    if normalization_error > 1e-6:
        raise ArithmeticError(f"Native density grid lost mass ({normalization_error:.3g})")
    ordinate = gaussian(0., means, sds).mean(axis=1)
    return Grid(edges, post / prior[:, :-1], ordinate / prior[:, -1]), normalization_error


def load_native(trial, work):
    d, report, coef, means, cov = read_trial(trial, work)
    participants = np.asarray(d.get("H_train"))
    if d["id"] != trial or d["version"] != PIN or participants.shape != (400, report.shape[1]):
        raise ValueError(f"Trial {trial} lacks its pinned native participant checkpoint")
    selected = np.array(d["selected"]) - 1
    if len(np.unique(selected)) != 20 or np.any((selected < 0) | (selected >= len(report))):
        raise ValueError("Invalid shared nominations")
    draws = report @ coef.T
    if not np.array_equal(selected, np.argsort(-draws.mean(axis=1), kind="stable")[:20]):
        raise ValueError("Stored nominations differ from the original posterior-mean ranking")
    return d, participants, report, selected, coef, means, cov


def split_grid(grid, n_participants):
    return tuple(Grid(grid.edges, grid.ratio[s], grid.ratio_zero[s])
                 for s in (slice(n_participants), slice(n_participants, None)))


def score_trial(trial, work):
    artifact = work / f"eb-{trial:03}.json"
    if artifact.exists():
        old = json.loads(artifact.read_text())
        if old.get("protocol") == 1:
            return old
        raise ValueError(f"Use a new output directory for a changed protocol ({artifact})")
    d, participants, report, selected, _, means, cov = load_native(trial, work)
    contrasts = np.vstack((participants, report[selected]))
    diag = {"mcmc_pass": d["valid"], "draws_per_chain": d["keep"], "mcmc": d["diagnostics"],
            "max_native_prediction_error": d["native_train_max_error"], "fits": {}}
    endpoints = {"ordinary": np.array(d["ordinary"])[selected].tolist(),
                 "tolerance": np.array(d["band"])[selected].tolist()}
    try:
        projected = project_conditionals(contrasts, means, cov)
        grid, diag["density_normalization_error"] = native_grid(contrasts, *projected)
        learning, reporting = split_grid(grid, len(participants))
    except (ArithmeticError, ValueError, np.linalg.LinAlgError) as error:
        diag["grid_error"] = str(error)
    else:
        for method, atom in (("continuous", False), ("exact_zero", True)):
            try:
                prior, fit = fit_prior(learning, atom, seed=5150000 + trial)
                updated = reporting.update(prior)
                interval = updated.quantiles([.025, .975])
                if not np.isfinite(interval).all() or np.any(interval[:, 0] > interval[:, 1]):
                    raise ArithmeticError("Invalid updated equal-tailed interval")
                endpoints[method] = interval.tolist()
                diag["fits"][method] = fit | {"reported_atom_probability": updated.atom_probability.tolist()}
            except (ArithmeticError, ValueError, np.linalg.LinAlgError) as error:
                diag["fits"][method] = {"error": str(error)}

    rare = report[selected, -1].astype(int) if d["scenario"] in ("rarebenefit", "rareharm") else np.zeros(20, int)
    result = {"protocol": 1, "id": trial, "scenario": d["scenario"],
              "profile": (selected + 1).tolist(), "truth": np.asarray(d["truth"])[selected].tolist(),
              "rare": rare.tolist(), "intervals": endpoints, "diagnostics": diag,
              "draws_per_profile": DRAWS_PER_PROFILE, "step": GRID_STEP}
    staging = artifact.with_suffix(".tmp")
    staging.write_text(json.dumps(result, allow_nan=False, separators=(",", ":")))
    staging.replace(artifact)
    return result
