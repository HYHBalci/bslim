"""Apply Mark's sampled refit loop to the projected zero-spike Gaussian slab."""

from dataclasses import dataclass
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import ndtr

HERE = Path(__file__).resolve().parent
MARK_EB = HERE.parent / "mark-eb"
sys.path.insert(0, str(MARK_EB))

from mixture_update import (CONVERGENCE_WINDOW, DRAWS_PER_PROFILE, EVIDENCE_TOLERANCE,
                            Grid, KS_TOLERANCE, LOG_SQRT_2PI, MAX_ITERATIONS, Posterior)
from native_eb import load_native, native_grid, project_conditionals, split_grid
from run_study import FIRST, LAST, ROOT, WORK as NATIVE_WORK


WORK = ROOT / "tmp" / "mark-eb-projected-20261208"
PROTOCOL = "projected-spike-v1"
MIN_SD, MAX_SD = .25, 4.
STARTS = ((.50, .55), (.20, 1.0))
NEW_METHODS = ("projected_spike_slab", "constant_spike_slab")


def projected_geometry(participants, reported):
    """Use a leading one and participant-standardized slopes for the new slab."""
    x = participants[:, 1:]
    center, sd = x.mean(axis=0), x.std(axis=0, ddof=1)
    both = np.vstack((participants, reported))
    if not (np.all(both[:, 0] == 1) and np.all(np.isfinite(both)) and np.all(sd > 0)):
        raise ValueError("The projection requires an intercept and nonconstant finite covariates")
    z = np.column_stack((both[:, 0], (both[:, 1:] - center) / sd))
    k = np.einsum("ij,ij->i", z, z)
    return k, center, sd


@dataclass(frozen=True)
class SpikeSlab:
    spike_weight: float
    slab_sd: float

    def cdf(self, standardized_points):
        return (1 - self.spike_weight) * ndtr(standardized_points / self.slab_sd) + (
            self.spike_weight * (standardized_points >= 0)
        )


class Projection:
    def __init__(self, grid: Grid, k):
        self.grid = grid
        k = np.asarray(k, dtype=float)
        if k.shape != grid.ratio_zero.shape or not np.all(np.isfinite(k) & (k > 0)):
            raise ValueError("Every profile needs one finite positive variance multiplier")
        if grid.ratio.shape != (len(k), len(grid.points)):
            raise ValueError("Projection and evidence grid do not align")
        self.standardized_square = grid.points[None, :] ** 2 / k[:, None]
        step = grid.edges[1] - grid.edges[0]
        self.measure = (step * np.exp(-LOG_SQRT_2PI)) * grid.ratio / np.sqrt(k[:, None])
        self._prev_sd = None
        self._prev_cumulative = None

    def slab_cumulative(self, slab_sd):
        """Cumulative midpoint quadrature of r_i against N(0, s^2 k_i)."""
        if slab_sd != self._prev_sd:
            cumulative = np.exp((-0.5 / slab_sd**2) * self.standardized_square)
            cumulative *= self.measure
            cumulative /= slab_sd
            np.cumsum(cumulative, axis=1, out=cumulative)
            self._prev_sd, self._prev_cumulative = slab_sd, cumulative
        return self._prev_cumulative

    def update(self, params):
        cumulative = (1 - params.spike_weight) * self.slab_cumulative(params.slab_sd)
        atom_mass = params.spike_weight * self.grid.ratio_zero
        normalizer = cumulative[:, -1] + atom_mass
        if not np.all(np.isfinite(normalizer) & (normalizer > 0)):
            raise ArithmeticError("A revised marginal has zero or invalid evidence")
        return Posterior(self.grid.edges, cumulative, atom_mass, normalizer)


def fit_sample(standardized_square, atoms, previous):
    """Maximum likelihood for the observed atom draws and the profile-indexed slab draws."""
    slab = standardized_square[~atoms]
    sd = float(np.clip(np.sqrt(slab.mean()), MIN_SD, MAX_SD)) if len(slab) else previous.slab_sd
    return SpikeSlab(float(atoms.mean()), sd)


def fit_prior(learning, seed, draws=DRAWS_PER_PROFILE):
    n_profiles = len(learning.grid.ratio_zero)
    uniforms = (np.arange(draws) + np.random.default_rng(seed).random((n_profiles, 1))) / draws
    profile = np.arange(n_profiles)[:, None]
    check_points = np.linspace(-24, 24, 4801)
    runs = []
    for start in STARTS:
        params = SpikeSlab(*start)
        posterior = learning.update(params)
        trace = [{**vars(params), "log_evidence": float(np.log(posterior.normalizer).mean()),
                  "ks_window": None, "evidence_window": None}]
        cdfs = [params.cdf(check_points)]
        converged = False
        for iteration in range(1, MAX_ITERATIONS + 1):
            bins, atoms, _ = posterior.invert(uniforms)
            params = fit_sample(learning.standardized_square[profile, bins], atoms, params)
            posterior = learning.update(params)
            cdfs.append(params.cdf(check_points))
            record = {**vars(params), "log_evidence": float(np.log(posterior.normalizer).mean()),
                      "ks_window": None, "evidence_window": None}
            trace.append(record)
            if iteration >= CONVERGENCE_WINDOW:
                recent = trace[-CONVERGENCE_WINDOW - 1:]
                ks = float(np.ptp(cdfs[-CONVERGENCE_WINDOW - 1:], axis=0).max())
                # The jump's left and right limits differ by symmetric half-masses.
                evidence = float(np.ptp([r["log_evidence"] for r in recent]))
                record.update(ks_window=ks, evidence_window=evidence)
                if ks <= KS_TOLERANCE and evidence <= EVIDENCE_TOLERANCE:
                    converged = True
                    break
        runs.append((params, {"start": list(start), "converged": converged,
                             "iterations": iteration, "trace": trace}))
    winner = max(range(len(runs)), key=lambda i: runs[i][1]["trace"][-1]["log_evidence"])
    return runs[winner][0], {"winner": winner, "starts": [record for _, record in runs]}


def load_panel(trial, native_work=NATIVE_WORK):
    d, participants, report, selected, _, means, cov = load_native(trial, native_work)
    h = np.vstack((participants, report[selected]))
    geometry, center, sd = projected_geometry(participants, report[selected])
    return d, selected, h, geometry, center, sd, project_conditionals(h, means, cov)


def two_methods(grid, k, trial, draws=DRAWS_PER_PROFILE, seed=None):
    n_participants = len(k) - 20
    learning, reporting = split_grid(grid, n_participants)
    fits, bounds = {}, {}
    for method, multiplier in zip(NEW_METHODS, (k, np.ones_like(k))):
        try:
            source = Projection(learning, multiplier[:n_participants])
            target = Projection(reporting, multiplier[n_participants:])
            params, fit = fit_prior(source, 5150000 + trial if seed is None else seed, draws)
            posterior = target.update(params)
            endpoints = posterior.quantiles([.025, .975])
            if not np.isfinite(endpoints).all() or np.any(endpoints[:, 0] > endpoints[:, 1]):
                raise ArithmeticError("Invalid revised interval endpoints")
            fits[method] = fit | {"reported_atom_probability": posterior.atom_probability.tolist()}
            bounds[method] = endpoints.tolist()
        except (ArithmeticError, ValueError) as error:
            fits[method] = {"error": str(error)}
    return fits, bounds


def score_trial(trial, work=WORK, native_work=NATIVE_WORK):
    checkpoint = work / f"projected-{trial:04}.json"
    if checkpoint.exists():
        previous = json.loads(checkpoint.read_bytes())
        if previous["protocol"] != PROTOCOL or previous["id"] != trial:
            raise ValueError(f"Invalid scoring checkpoint in {checkpoint}")
        return trial
    d, selected, h, k, center, sd, conditionals = load_panel(trial, native_work)
    if not d["valid"]:
        raise ValueError(f"The original native fit for trial {trial} failed convergence")
    rare_case = d["scenario"] in ("rarebenefit", "rareharm")
    rare = h[400:, -1].astype(int).tolist() if rare_case else [0] * 20
    grid, normalization_error = native_grid(h, *conditionals)
    fits, intervals = two_methods(grid, k, trial)
    geometry = {"centers": center.tolist(), "sample_sds": sd.tolist(), "selected_k": k[400:].tolist(),
                "training_k_min": float(k[:400].min()), "training_k_max": float(k[:400].max()),
                "training_k_median": float(np.median(k[:400]))}
    if rare_case:
        for group, indicator in (("rare", 1), ("other", 0)):
            present = h[:400, -1].astype(int) == indicator
            geometry[f"training_{group}_k_median"] = float(np.median(k[:400][present]))
    record = {"protocol": PROTOCOL, "id": trial, "scenario": d["scenario"],
              "profile": (selected + 1).tolist(), "truth": np.asarray(d["truth"])[selected].tolist(),
              "rare": rare, "geometry": geometry, "grid_normalization_error": normalization_error,
              "fits": fits, "intervals": intervals}
    staging = checkpoint.with_suffix(".tmp")
    staging.write_text(json.dumps(record, allow_nan=False, separators=(",", ":")))
    staging.replace(checkpoint)
    return trial
