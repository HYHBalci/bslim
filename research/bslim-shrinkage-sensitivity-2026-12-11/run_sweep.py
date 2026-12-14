"""Evaluate the joint B-SLIM posterior under alternative local half-Cauchy scales."""

import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import exp1


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WORK = ROOT / "tmp" / "mark-eb-issue-5"
SCALES = (0.5, 1.0, 2.0, 4.0, 8.0)
SCENARIOS = ("aligned06", "aligned10", "weak005", "weak022", "rarebenefit", "rareharm", "zero")
PIN = "5ea43eeffcbd8efc387eb485b71f88f854be5e59"


def log_scaled_exp1(q):
    """Stable log(exp(q) E1(q)), the Gaussian/half-Cauchy marginal kernel."""
    q = np.maximum(np.asarray(q), np.finfo(float).tiny)
    out = np.empty_like(q)
    regular = q < 500
    out[regular] = q[regular] + np.log(exp1(q[regular]))
    inverse = 1 / q[~regular]
    out[~regular] = np.log(inverse * (1 - inverse + 2 * inverse**2 - 6 * inverse**3 + 24 * inverse**4))
    return out


def prior_weights(raw, k, scale):
    # Integrate every local lambda out of p(beta, sigma | data). This targets the
    # full model with a changed coefficient prior, including its nuisance fit.
    q = raw[:, 1:k] ** 2 / (2 * raw[:, -1, None])
    log_weights = (-np.log(scale) + log_scaled_exp1(q / scale**2) - log_scaled_exp1(q)).sum(axis=1)
    weights = np.exp(log_weights - log_weights.max())
    return weights / weights.sum()


def read_trial(trial):
    path = WORK / f"fit-{trial}.json"
    meta = json.loads(path.read_text())
    raw = np.fromfile(path.with_suffix(".bin"), dtype="<f8").reshape((-1, meta["ncols"]), order="F")
    h = np.asarray(meta["H"])
    assert meta["id"] == trial and meta["version"] == PIN and meta["valid"]
    assert len(raw) == 4 * meta["keep"] and raw.shape[1] == 3 * h.shape[1]
    assert np.isfinite(raw).all() and (raw[:, -1] > 0).all()
    return meta, h, raw


def weighted_quantiles(values, weights, order=None):
    order = np.argsort(values, axis=0, kind="stable") if order is None else order
    sorted_values = np.take_along_axis(values, order, axis=0)
    sorted_weights = weights[order]
    centers = np.cumsum(sorted_weights, axis=0) - 0.5 * sorted_weights
    positions = (centers - centers[0]) / (centers[-1] - centers[0])
    return np.asarray([np.interp([0.025, 0.975], positions[:, i], sorted_values[:, i])
                       for i in range(values.shape[1])])


def direction_rule(probability, target=0.05):
    direction = np.where(probability >= 0.5, 1, -1)
    error = np.minimum(probability, 1 - probability)
    order = np.argsort(error, kind="stable")
    eligible = np.flatnonzero(np.cumsum(error[order]) / np.arange(1, len(order) + 1) <= target + 1e-14)
    declared = np.zeros(len(order), dtype=bool)
    if len(eligible):
        declared[order[:eligible[-1] + 1]] = True
    return declared, direction


def discovery_metrics(declared, direction, truth, population, rare):
    wrong = direction * truth <= 1e-10
    correct = declared & ~wrong
    count = int(declared.sum())
    metrics = {"fdr": float((declared & wrong).sum() / max(count, 1)), "discoveries": count,
               "correct_discoveries": int(correct.sum()), "zero_discoveries": int(count == 0),
               "population_fdr": float(population[declared & wrong].sum() / max(population[declared].sum(), 1e-300))}
    for label, direction_mask in (("benefit", direction > 0), ("harm", direction < 0)):
        calls = declared & direction_mask
        metrics[f"{label}_fdr"] = float((calls & wrong).sum() / max(calls.sum(), 1))
        metrics[f"{label}_discoveries"] = int(calls.sum())
    for label, truth_mask in (("true_benefit_rate", truth > 1e-10), ("true_harm_rate", truth < -1e-10),
                              ("rare_correct_rate", rare & (np.abs(truth) > 1e-10))):
        metrics[label] = float(correct[truth_mask].mean()) if truth_mask.any() else None
    return metrics


def batch_mean_mcse(raw, k, scale, values):
    # Sixteen consecutive batches in each of the four original chains.
    batches = []
    for chain in np.split(np.arange(len(raw)), 4):
        for batch in np.array_split(chain, 16):
            weights = prior_weights(raw[batch], k, scale)
            batches.append(weights @ values[batch])
    return np.std(batches, axis=0, ddof=1) / np.sqrt(len(batches))


def numerical_checks():
    maximum_error = 0.0
    for beta in (0.01, 0.2, 1.0, 4.0):
        for scale in SCALES:
            density = quad(lambda local: np.exp(-beta**2 / (2 * local**2)) / local *
                           (2 * scale / (np.pi * (scale**2 + local**2))) / np.sqrt(2 * np.pi),
                           0, np.inf, epsabs=1e-11)[0]
            analytic = np.exp(log_scaled_exp1(np.asarray([beta**2 / (2 * scale**2)]))[0]) / (
                np.pi * np.sqrt(2 * np.pi) * scale)
            maximum_error = max(maximum_error, abs(density / analytic - 1))
    assert maximum_error < 1e-7
    return {"marginal_density_relative_error": maximum_error}


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        fields = list(dict.fromkeys(key for row in rows for key in row))
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def bootstrap_summary(rows):
    rng = np.random.default_rng(11612026)
    bootstrap = rng.integers(0, 50, size=(10000, 50))
    keys = [key for key in rows[0] if key not in ("trial", "scenario", "scale")]
    summary, differences = [], []
    for scenario in SCENARIOS:
        baseline = [r for r in rows if r["scenario"] == scenario and r["scale"] == 1]
        for scale in SCALES:
            subset = [r for r in rows if r["scenario"] == scenario and r["scale"] == scale]
            assert len(subset) == len(baseline) == 50
            result = {"scenario": scenario, "scale": scale, "trials": 50}
            difference = result.copy()
            for key in keys:
                vals = np.array([r[key] if r[key] is not None else np.nan for r in subset], dtype=float)
                base = np.array([r[key] if r[key] is not None else np.nan for r in baseline], dtype=float)
                if np.isnan(vals).all():
                    result[key] = difference[key] = None
                    continue
                assert np.isfinite(vals).all() and np.isfinite(base).all()
                result[key] = float(vals.mean())
                difference[key] = float((vals - base).mean())
                if key in ("fdr", "top_fcr", "bottom_fcr", "top_width", "bottom_width", "discoveries",
                           "rare_fcr", "rare_width", "rare_correct_rate", "mean_abs_change", "declaration_changes"):
                    for target, distribution in ((result, vals), (difference, vals - base)):
                        bounds = np.quantile(distribution[bootstrap].mean(axis=1), [.025, .975])
                        target[f"{key}_lo"], target[f"{key}_hi"] = map(float, bounds)
            summary.append(result)
            differences.append(difference)
    return summary, differences


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "results")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    checks = numerical_checks()
    rows = []
    max_baseline_endpoint_error = 0.0
    with gzip.open(args.output / "profile-posteriors.csv.gz", "wt", newline="", encoding="utf-8") as stream:
        writer = None
        for trial in range(7001, 7351):
            meta, h, raw = read_trial(trial)
            k = h.shape[1]
            beta = raw[:, :k]
            values = beta @ h.T
            population = np.asarray(meta["w"])
            delta = values - (values @ population)[:, None]
            truth = np.asarray(meta["truth"])
            rare = h[:, -1] == 1 if meta["scenario"] in ("rarebenefit", "rareharm") else np.zeros(len(h), bool)
            top = np.asarray(meta["selected"]) - 1
            baseline_mean = values.mean(axis=0)
            baseline_sd = values.std(axis=0)
            baseline_interval = np.quantile(values, [.025, .975], axis=0).T
            max_baseline_endpoint_error = max(max_baseline_endpoint_error,
                                             float(np.max(np.abs(baseline_interval - meta["ordinary"]))))
            assert np.array_equal(top, np.argsort(-baseline_mean, kind="stable")[:20])
            bottom = np.argsort(baseline_mean, kind="stable")[:20]
            baseline_probability = np.mean(values > 0, axis=0)
            baseline_declaration, baseline_direction = direction_rule(baseline_probability)
            order = np.argsort(values, axis=0, kind="stable")
            delta_order = np.argsort(delta, axis=0, kind="stable")
            baseline_delta_interval = np.quantile(delta, [.025, .975], axis=0).T
            baseline_mcse = batch_mean_mcse(raw, k, 1, values)
            for scale in SCALES:
                weights = prior_weights(raw, k, scale)
                mean = weights @ values
                variance = weights @ values**2 - mean**2
                interval = weighted_quantiles(values, weights, order)
                delta_mean = weights @ delta
                delta_interval = weighted_quantiles(delta, weights, delta_order)
                probability = weights @ (values > 0)
                declared, direction = direction_rule(probability)
                fcr = (truth < interval[:, 0]) | (truth > interval[:, 1])
                width = interval[:, 1] - interval[:, 0]
                mcse = batch_mean_mcse(raw, k, scale, values)
                changes = (declared != baseline_declaration) | (declared & (direction != baseline_direction))
                metrics = {"trial": trial, "scenario": meta["scenario"], "scale": scale,
                           "weight_ess": float(1 / (weights @ weights)), "maximum_weight": float(weights.max()),
                           "mean_abs_change": float(np.mean(np.abs(mean - baseline_mean))),
                           "max_abs_change": float(np.max(np.abs(mean - baseline_mean))),
                           "mean_change_in_sd": float(np.mean(np.abs(mean - baseline_mean) / baseline_sd)),
                           "max_change_in_sd": float(np.max(np.abs(mean - baseline_mean) / baseline_sd)),
                           "endpoint_change": float(np.mean(np.abs(interval - baseline_interval))),
                           "width_change": float(np.mean(width / np.diff(baseline_interval, axis=1)[:, 0] - 1)),
                           "delta_mean_change": float(np.mean(np.abs(delta_mean - delta.mean(axis=0)))),
                           "delta_endpoint_change": float(np.mean(np.abs(delta_interval - baseline_delta_interval))),
                           "sign_probability_change": float(np.mean(np.abs(probability - baseline_probability))),
                           "declaration_changes": float(changes.mean()),
                           "mean_mcse": float(mcse.mean()), "baseline_mean_mcse": float(baseline_mcse.mean()),
                           "top_fcr": float(fcr[top].mean()), "top_width": float(width[top].mean()),
                           "bottom_fcr": float(fcr[bottom].mean()), "bottom_width": float(width[bottom].mean()),
                           "grid_fcr": float(fcr.mean()), "grid_width": float(width.mean()),
                           "population_fcr": float(population @ fcr),
                           "rare_fcr": float(fcr[rare].mean()) if rare.any() else None,
                           "rare_width": float(width[rare].mean()) if rare.any() else None,
                           "rare_mean_change": float(np.mean(np.abs(mean[rare] - baseline_mean[rare]))) if rare.any() else None,
                           "interval_exclusion_fdr": float(np.mean((direction * truth <= 1e-10)[
                               (interval[:, 0] > 0) | (interval[:, 1] < 0)]))
                           if np.any((interval[:, 0] > 0) | (interval[:, 1] < 0)) else 0.0}
                metrics.update(discovery_metrics(declared, direction, truth, population, rare))
                for j in range(k):
                    coef_mean = float(weights @ beta[:, j])
                    metrics[f"beta{j}_mean"] = coef_mean
                    metrics[f"beta{j}_change"] = coef_mean - float(beta[:, j].mean())
                # All rows need the same columns across the two basis sizes.
                for j in range(k, 4):
                    metrics[f"beta{j}_mean"] = metrics[f"beta{j}_change"] = None
                rows.append(metrics)
                for i in range(len(h)):
                    profile = {"trial": trial, "scenario": meta["scenario"], "scale": scale, "profile": i + 1,
                               "truth": truth[i], "population_weight": population[i], "rare": int(rare[i]),
                               "top20": int(i in top), "bottom20": int(i in bottom),
                               "mean": mean[i], "sd": np.sqrt(max(variance[i], 0)),
                               "lower": interval[i, 0], "upper": interval[i, 1], "probability_positive": probability[i],
                               "delta_mean": delta_mean[i], "delta_lower": delta_interval[i, 0],
                               "delta_upper": delta_interval[i, 1], "declared_direction": int(declared[i] * direction[i]),
                               "mean_change": mean[i] - baseline_mean[i], "mean_mcse": mcse[i]}
                    if writer is None:
                        writer = csv.DictWriter(stream, fieldnames=list(profile))
                        writer.writeheader()
                    writer.writerow(profile)
            if (trial - 7000) % 25 == 0:
                print(f"Scored {trial - 7000}/350 archived trials", flush=True)
    assert max_baseline_endpoint_error < 1e-12
    checks["baseline_endpoint_error"] = max_baseline_endpoint_error
    checks["minimum_weight_ess"] = min(r["weight_ess"] for r in rows)
    checks["maximum_weight"] = max(r["maximum_weight"] for r in rows)
    checks["all_original_chains_pass"] = True
    checks["method"] = "Joint posterior reweighting with all local scales analytically integrated out"
    checks["scales"] = SCALES
    checks["trials"] = 350
    checks["decision_rule"] = "Largest prefix with mean posterior sign error <= .05 on the complete profile grid"
    write_csv(args.output / "trial-metrics.csv", rows)
    summary, differences = bootstrap_summary(rows)
    write_csv(args.output / "scenario-results.csv", summary)
    write_csv(args.output / "paired-differences.csv", differences)
    (args.output / "verification.json").write_text(json.dumps(checks, indent=2) + "\n")
    print(json.dumps(checks, indent=2), flush=True)


if __name__ == "__main__":
    main()
