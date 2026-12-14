"""Mark's marginal prior replacement and sampled maximum-likelihood loop."""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp, ndtr


LOG_SQRT_2PI = np.log(2 * np.pi) / 2
MIN_SD, MAX_SD = .025, 4.
MIN_LOCATION, MAX_LOCATION = .01, 4.
LOGIT_LIMIT = 18.
MAX_ITERATIONS = 240
KS_TOLERANCE = .002
EVIDENCE_TOLERANCE = .00010
CONVERGENCE_WINDOW = 5
DRAWS_PER_PROFILE = 64


def gaussian(x, mean, sd):
    return np.exp(-.5 * ((x - mean) / sd) ** 2 - LOG_SQRT_2PI) / sd


@dataclass
class Prior:
    weights: np.ndarray
    means: np.ndarray
    sds: np.ndarray
    atom: bool

    @property
    def components(self):
        return [0, 2] if self.atom else [0, 1, 2]

    def density(self, points):
        k = self.components
        return self.weights[k] @ gaussian(points, self.means[k, None], self.sds[k, None])

    def cdf(self, points, left=False):
        k = self.components
        result = self.weights[k] @ ndtr((points - self.means[k, None]) / self.sds[k, None])
        if self.atom:
            jump = points > 0 if left else points >= 0
            result += self.weights[1] * jump
        return result

    def record(self):
        return {"weights": self.weights.tolist(), "means": self.means.tolist(),
                "sds": self.sds.tolist(), "atom": self.atom}


def initial_priors(atom):
    for label, weight, mean, sd in (
        ("dispersed", [.25, .50, .25], [-.75, 0, .75], [.55, .15, .55]),
        ("overlapping", [.40, .20, .40], [-.35, 0, .35], [.65, .30, .65]),
    ):
        if atom:
            sd[1] = 0.
        yield label, Prior(np.array(weight), np.array(mean), np.array(sd), atom)


@dataclass
class Grid:
    edges: np.ndarray       # Equally spaced, with zero at the middle edge.
    ratio: np.ndarray       # Original posterior density / original prior density at midpoints.
    ratio_zero: np.ndarray  # The same ratio evaluated at zero, with no bin width.

    @property
    def points(self):
        return (self.edges[1:] + self.edges[:-1]) / 2

    def update(self, prior):
        step = self.edges[1] - self.edges[0]
        cumulative = self.ratio * (prior.density(self.points) * step)
        np.cumsum(cumulative, axis=1, out=cumulative)
        atom_mass = self.ratio_zero * prior.weights[1] if prior.atom else np.zeros(len(cumulative))
        normalizer = cumulative[:, -1] + atom_mass
        if not np.all(np.isfinite(normalizer) & (normalizer > 0)):
            raise ArithmeticError("Posterior evidence must be finite and positive for each profile")
        return Posterior(self.edges, cumulative, atom_mass, normalizer)


@dataclass
class Posterior:
    edges: np.ndarray
    cumulative: np.ndarray  # Unnormalized continuous mass through each right edge.
    atom_mass: np.ndarray
    normalizer: np.ndarray

    @property
    def atom_probability(self):
        return self.atom_mass / self.normalizer

    def invert(self, uniforms):
        """Return continuous-bin indices and the positions inside the atom's CDF jump."""
        target = self.normalizer[:, None] * np.broadcast_to(uniforms, (len(self.normalizer), uniforms.shape[-1]))
        before_zero = self.cumulative[:, self.cumulative.shape[1] // 2 - 1, None]
        after_zero = before_zero + self.atom_mass[:, None]
        at_zero = (target > before_zero) & (target <= after_zero)
        target -= self.atom_mass[:, None] * (target > after_zero)
        indices = np.empty(target.shape, dtype=np.intp)
        for i, row in enumerate(self.cumulative):
            indices[i] = np.minimum(np.searchsorted(row, target[i], side="left"), len(row) - 1)
        return indices, at_zero, target

    def sample_counts(self, uniforms):
        bins, atoms, _ = self.invert(uniforms)
        return np.bincount(bins[~atoms], minlength=self.cumulative.shape[1]), int(atoms.sum())

    def quantiles(self, probabilities):
        bins, atoms, target = self.invert(np.asarray(probabilities))
        rows = np.arange(len(bins))[:, None]
        previous = np.where(bins > 0, self.cumulative[rows, bins - 1], 0.)
        bin_mass = self.cumulative[rows, bins] - previous
        fraction = np.zeros_like(target)
        np.divide(target - previous, bin_mass, out=fraction, where=(~atoms & (bin_mass > 0)))
        values = self.edges[bins] + np.clip(fraction, 0., 1.) * (self.edges[bins + 1] - self.edges[bins])
        return np.where(atoms, 0., values)


def fit_sample(points, counts, n_atoms, current):
    """Locally maximize the pooled sample likelihood, including the observed atom count."""
    continuous_count = counts.sum()
    k = current.components
    p0 = n_atoms / (n_atoms + continuous_count)
    if not continuous_count:
        return Prior(np.array([0., 1., 0.]), current.means, current.sds, True), True

    nonempty = counts > 0
    x = points[None, nonempty]
    frequencies = counts[nonempty] / continuous_count
    n_logits = len(k) - 1
    start_weights = np.maximum(current.weights[k], 1e-16)
    logits = np.clip(np.log(start_weights[:-1] / start_weights[-1]), -LOGIT_LIMIT, LOGIT_LIMIT)
    start = np.r_[logits, current.means[[0, 2]], np.log(current.sds[k])]
    bounds = [(-LOGIT_LIMIT, LOGIT_LIMIT)] * n_logits
    bounds += [(-MAX_LOCATION, -MIN_LOCATION), (MIN_LOCATION, MAX_LOCATION)]
    bounds += [(np.log(MIN_SD), np.log(MAX_SD))] * len(k)

    def unpack(params):
        logweights = np.r_[params[:n_logits], 0.]
        logweights -= logsumexp(logweights)
        locations = np.array([params[n_logits], 0., params[n_logits + 1]])
        log_sds = params[n_logits + 2:]
        return logweights, locations, log_sds

    def objective(params):
        logweights, locations, log_sds = unpack(params)
        sds = np.exp(log_sds[:, None])
        standardized = (x - locations[k, None]) / sds
        logs = (logweights - log_sds - LOG_SQRT_2PI)[:, None] - .5 * standardized ** 2
        logdensity = logsumexp(logs, axis=0)
        responsibility = np.exp(logs - logdensity) * frequencies
        d_logits = responsibility.sum(axis=1)[:-1] - np.exp(logweights[:-1])
        d_means = np.sum(responsibility * standardized / sds, axis=1)[[0, -1]]
        d_sds = np.sum(responsibility * (standardized ** 2 - 1), axis=1)
        return -float(logdensity @ frequencies), -np.r_[d_logits, d_means, d_sds]

    result = minimize(objective, start, jac=True, bounds=bounds, method="L-BFGS-B",
                      options={"maxiter": 200, "ftol": 1e-10, "gtol": 1e-6})
    if not np.isfinite(result.fun) or result.fun > objective(start)[0] + 1e-9:
        raise ArithmeticError("Pooled-sample likelihood decreased at the mixture fit")
    logweights, means, log_sds = unpack(result.x)
    weights = np.array([0., p0, 0.])
    sds = np.zeros(3)
    weights[k] = (1 - p0) * np.exp(logweights)
    sds[k] = np.exp(log_sds)
    return Prior(weights, means, sds, current.atom), bool(result.success)


def fit_prior(grid, atom, seed, draws=DRAWS_PER_PROFILE):
    """Update, sample equally per participant, and refit from each prespecified start."""
    points = grid.points
    rng = np.random.default_rng(seed)
    uniforms = (np.arange(draws) + rng.random((len(grid.ratio), 1))) / draws
    check_points = np.linspace(-24, 24, 4801)
    runs = []
    for label, prior in initial_priors(atom):
        posterior = grid.update(prior)
        trace = [{**prior.record(), "log_evidence": float(np.log(posterior.normalizer).mean()),
                  "sample_fit_ok": None, "ks_window": None, "evidence_window": None}]
        cdfs = [prior.cdf(check_points)]
        converged = False
        for iteration in range(1, MAX_ITERATIONS + 1):
            counts, n_atoms = posterior.sample_counts(uniforms)
            prior, fit_ok = fit_sample(points, counts, n_atoms, prior)
            posterior = grid.update(prior)
            cdfs.append(prior.cdf(check_points))
            record = {**prior.record(), "log_evidence": float(np.log(posterior.normalizer).mean()),
                      "sample_fit_ok": fit_ok, "ks_window": None, "evidence_window": None}
            trace.append(record)
            if iteration >= CONVERGENCE_WINDOW:
                recent = trace[-CONVERGENCE_WINDOW - 1:]
                reference_cdfs = np.asarray(cdfs[-CONVERGENCE_WINDOW - 1:])
                ks = float(np.ptp(reference_cdfs, axis=0).max())
                if atom:
                    # Check the left and right limits of the jump explicitly.
                    left_limits = reference_cdfs[:, len(check_points) // 2] - np.array([
                        item["weights"][1] for item in recent
                    ])
                    ks = max(ks, float(np.ptp(left_limits)))
                evidence = float(np.ptp([item["log_evidence"] for item in recent]))
                record.update(ks_window=ks, evidence_window=evidence)
                converged = ks <= KS_TOLERANCE and evidence <= EVIDENCE_TOLERANCE and all(
                    item["sample_fit_ok"] for item in recent[1:]
                )
                if converged:
                    break
        runs.append((prior, {"start": label, "converged": converged, "iterations": iteration,
                            "trace": trace, "sample_fit_limits": sum(
                                item["sample_fit_ok"] is False for item in trace)}))

    winner = max(range(len(runs)), key=lambda i: runs[i][1]["trace"][-1]["log_evidence"])
    return runs[winner][0], {"winner": winner, "starts": [record for _, record in runs]}
