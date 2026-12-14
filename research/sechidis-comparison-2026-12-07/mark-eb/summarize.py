"""Summarize selected-interval performance with the trial as the resampling unit."""

import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np

from mixture_update import MIN_LOCATION, MIN_SD, Prior
from native_eb import METHODS
from run_study import FIRST, HERE, LAST, WORK


SCENARIOS = ("aligned06", "aligned10", "weak005", "weak022", "rarebenefit", "rareharm", "zero")
FAMILIES = ("continuous", "exact_zero")
BASELINES = ("ordinary", "tolerance")
BOOTSTRAPS = 20000
PAIRS = tuple((method, base) for base in BASELINES for method in FAMILIES) + (
    ("tolerance", "ordinary"), ("exact_zero", "continuous"),
)


def read_results(work):
    trials = []
    for trial_id in range(FIRST, LAST + 1):
        path = work / f"eb-{trial_id}.json"
        item = json.loads(path.read_bytes())
        if item["protocol"] != 1 or item["id"] != trial_id or item["scenario"] != SCENARIOS[(trial_id - FIRST) % 7]:
            raise ValueError(f"Unexpected trial ID or scenario in {path}")
        if len(set(item["profile"])) != 20 or len(item["truth"]) != 20 or len(item["rare"]) != 20:
            raise ValueError(f"Invalid 20-profile reporting set in trial {trial_id}")
        trials.append(item)
    return trials


def write_rows(path, rows):
    if not rows:
        return
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def monte_carlo(x, indices):
    if len(x) < 2:
        return {"mean": float(x.mean()) if len(x) else None, "mcse": None, "low": None, "high": None}
    low, high = np.quantile(x[indices].mean(axis=1), [.025, .975])
    return {"mean": float(x.mean()), "mcse": float(x.std(ddof=1) / np.sqrt(len(x))),
            "low": float(low), "high": float(high)}


def with_prefix(prefix, stats):
    return {f"{prefix}_{key}": value for key, value in stats.items()}


def transition(miss, base):
    return np.sum(base & ~miss, axis=1), np.sum(~base & miss, axis=1)


def prior_from(record):
    return Prior(np.asarray(record["weights"]), np.asarray(record["means"]), np.asarray(record["sds"]), record["atom"])


def winner_fit_rows(trials):
    starts = []
    for trial in trials:
        for method in FAMILIES:
            diagnostics = trial["diagnostics"]
            fit = diagnostics["fits"].get(method, {})
            runs = fit.get("starts", [])
            check_points = np.linspace(-12, 12, 2401)
            ks = None
            if runs:
                left, right = (prior_from(run["trace"][-1]) for run in runs)
                ks = max(float(np.max(np.abs(left.cdf(check_points) - right.cdf(check_points)))),
                         float(abs(left.cdf(np.array([0.]), left=True)[0] - right.cdf(np.array([0.]), left=True)[0])))
            for index, run in enumerate(runs or [{}]):
                final = run["trace"][-1] if run else {}
                weights = final.get("weights", [None] * 3)
                locations = final.get("means", [None] * 3)
                scales = final.get("sds", [None] * 3)
                starts.append({"scenario": trial["scenario"], "id": trial["id"], "method": method,
                               "start": run.get("start"), "winner": index == fit.get("winner"),
                               "iterations": run.get("iterations"), "converged": run.get("converged"),
                               "sample_fit_limits": run.get("sample_fit_limits"), "final_ks_window": final.get("ks_window"),
                               "final_evidence_window": final.get("evidence_window"), "log_evidence": final.get("log_evidence"),
                               "weight_negative": weights[0], "weight_zero": weights[1], "weight_positive": weights[2],
                               "mean_negative": locations[0], "mean_positive": locations[2],
                               "sd_negative": scales[0], "sd_zero": scales[1], "sd_positive": scales[2],
                               "any_negligible_component": bool(runs) and min(weights) < .005,
                               "active_scale_floor": bool(runs) and any(
                                   p >= .005 and abs(sd - MIN_SD) <= 1e-6 for p, sd in zip(weights, scales)),
                               "active_signed_mean_at_bound": bool(runs) and any(
                                   weights[j] >= .005 and abs(abs(locations[j]) - MIN_LOCATION) <= 1e-6 for j in (0, 2)),
                               "between_start_cdf_distance": ks, "native_valid": diagnostics["mcmc_pass"],
                               "native_rhat": diagnostics["mcmc"][0], "native_min_bulk_ess": diagnostics["mcmc"][1],
                               "native_min_tail_ess": diagnostics["mcmc"][2],
                               "zero_width_reports": sum(lo == hi for lo, hi in trial["intervals"].get(method, [])),
                               "error": fit.get("error", diagnostics.get("grid_error"))})
    return starts


def diagnostics_by_scenario(prior_fits):
    rows = []
    for scenario in SCENARIOS:
        for method in FAMILIES:
            members = [r for r in prior_fits if r["scenario"] == scenario and r["method"] == method]
            winners = [r for r in members if r["winner"]]
            rows.append({"scenario": scenario, "method": method, "scored": len(winners),
                         "converged": sum(r["converged"] for r in winners),
                         "maximum_iterations": sum(not r["converged"] for r in winners),
                         "starts_with_inner_limits": sum((r["sample_fit_limits"] or 0) > 0 for r in members),
                         "median_iterations": float(np.median([r["iterations"] for r in winners])) if winners else None,
                         "negligible_component": sum(r["any_negligible_component"] for r in winners),
                         "active_scale_floor": sum(r["active_scale_floor"] for r in winners),
                         "active_signed_mean_at_bound": sum(r["active_signed_mean_at_bound"] for r in winners),
                         "zero_weight_below_005": sum(r["weight_zero"] < .005 for r in winners),
                         "point_intervals": sum(r["zero_width_reports"] for r in winners),
                         "large_start_difference": sum(r["between_start_cdf_distance"] > .05 for r in winners),
                         "numerical_failures": sum(bool(r["error"]) for r in members)})
    return rows


def summarize(trials, output):
    scores, profiles, comparisons, differences, strata = [], [], [], [], []
    rng = np.random.default_rng(5152700)
    for scenario in SCENARIOS:
        selected = [trial for trial in trials if trial["scenario"] == scenario]
        n = len(selected)
        truth = np.asarray([t["truth"] for t in selected])
        rare = np.asarray([t["rare"] for t in selected], dtype=bool)
        valid = np.array([t["diagnostics"]["mcmc_pass"] for t in selected])
        intervals = {method: np.array([t["intervals"].get(method, np.full((20, 2), np.nan)) for t in selected])
                     for method in METHODS}
        available = {method: np.isfinite(value).all(axis=(1, 2)) for method, value in intervals.items()}
        complete = valid & np.logical_and.reduce(list(available.values()))
        converged = complete.copy()
        misses, widths = {}, {}
        for method, bounds in intervals.items():
            misses[method] = (truth < bounds[:, :, 0]) | (truth > bounds[:, :, 1])
            widths[method] = bounds[:, :, 1] - bounds[:, :, 0]
            if np.any(widths[method][available[method]] < 0):
                raise ValueError(f"Reversed endpoints for {scenario} {method}")
            if method in FAMILIES:
                for i, t in enumerate(selected):
                    fit = t["diagnostics"]["fits"].get(method, {})
                    if "winner" not in fit or not fit["starts"][fit["winner"]]["converged"]:
                        converged[i] = False

        for i, t in enumerate(selected):
            for method in METHODS:
                observed = bool(available[method][i])
                covered = ~misses[method][i]
                ordinary = ~misses["ordinary"][i]
                scores.append({"scenario": scenario, "id": t["id"], "method": method, "native_valid": valid[i],
                               "complete": complete[i], "both_loops_converged": converged[i], "available": observed,
                               "n_selected": len(covered), "n_selected_rare": int(rare[i].sum()),
                               "fcr": float(misses[method][i].mean()) if observed else None,
                               "mean_width": float(widths[method][i].mean()) if observed else None,
                               "rescues_vs_ordinary": int((covered & ~ordinary).sum()) if observed else None,
                               "new_misses_vs_ordinary": int((~covered & ordinary).sum()) if observed else None})
                for j, profile in enumerate(t["profile"]):
                    edge = intervals[method][i, j]
                    profiles.append({"scenario": scenario, "id": t["id"], "rank": j + 1, "profile": profile,
                                     "method": method, "true_cate": truth[i, j], "rare": int(rare[i, j]),
                                     "lower": float(edge[0]) if observed else None,
                                     "upper": float(edge[1]) if observed else None,
                                     "miss": int(misses[method][i, j]) if observed else None,
                                     "native_valid": valid[i]})

        for analysis, eligible in (("primary", complete), ("both_loops_converged", converged)):
            k = int(eligible.sum())
            indices = rng.integers(0, k, size=(BOOTSTRAPS, k)) if k else np.empty((0, 0), dtype=int)
            for method in METHODS:
                fcr = misses[method][eligible].mean(axis=1)
                mean_width = widths[method][eligible].mean(axis=1)
                comparisons.append({"scenario": scenario, "analysis": analysis, "method": method,
                                    "trials": k, "configured_trials": n, "reports": 20 * k,
                                    "native_mcmc_failures": int((~valid).sum()),
                                    "method_failures": int((~available[method]).sum()),
                                    **with_prefix("fcr", monte_carlo(fcr, indices)),
                                    **with_prefix("width", monte_carlo(mean_width, indices)),
                                    "fcr_all_trials_min": float(fcr.sum() / n),
                                    "fcr_all_trials_max": float((fcr.sum() + n - k) / n),
                                    # FCR <= P(a trial has at least one miss).
                                    "zero_miss_upper_bound": 1 - .05 ** (1 / k) if k and not fcr.any() else None})
            for method, base in PAIRS:
                miss, ref = misses[method][eligible], misses[base][eligible]
                rescued, new = transition(miss, ref)
                fcr = miss.mean(axis=1) - ref.mean(axis=1)
                np.testing.assert_allclose(fcr, (new - rescued) / 20, atol=1e-12)
                width = (widths[method][eligible] - widths[base][eligible]).mean(axis=1)
                differences.append({"scenario": scenario, "analysis": analysis, "method": method, "baseline": base,
                                    "trials": k, "rescues": int(rescued.sum()), "new_misses": int(new.sum()),
                                    **with_prefix("fcr_delta", monte_carlo(fcr, indices)),
                                    **with_prefix("width_delta", monte_carlo(width, indices))})
            if analysis != "primary":
                continue
            for label, mask in (("rare", rare), ("weak_nonzero", (0 < abs(truth)) & (abs(truth) <= .25)),
                                ("exact_zero", truth == 0)):
                mask = mask[eligible]
                count = mask.sum(axis=1)
                if not count.sum():
                    continue
                boot_n = count[indices].sum(axis=1)
                good = boot_n > 0
                for method in METHODS:
                    covered = (mask & ~misses[method][eligible]).sum(axis=1)
                    quantiles = np.quantile(covered[indices[good]].sum(axis=1) / boot_n[good], [.025, .975])
                    strata.append({"scenario": scenario, "stratum": label, "method": method,
                                   "trials_with_selected_stratum": int(np.count_nonzero(count)),
                                   "selected": int(count.sum()), "covered": int(covered.sum()),
                                   "coverage": float(covered.sum() / count.sum()),
                                   "coverage_low": float(quantiles[0]), "coverage_high": float(quantiles[1])})

    prior_fits = winner_fit_rows(trials)
    for filename, rows in (("selected_intervals.csv.gz", profiles), ("paired_trial_metrics.csv", scores),
                           ("comparison.csv", comparisons), ("paired_differences.csv", differences),
                           ("stratum_coverage.csv", strata), ("prior_fits.csv", prior_fits),
                           ("numerical_diagnostics.csv", diagnostics_by_scenario(prior_fits))):
        write_rows(output / filename, rows)
    with gzip.open(output / "parameter_trajectories.jsonl.gz", "wt", encoding="utf-8") as stream:
        for trial in trials:
            metadata = {k: trial[k] for k in ("id", "scenario", "protocol", "diagnostics", "step", "draws_per_profile")}
            stream.write(json.dumps(metadata, allow_nan=False, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, default=WORK)
    args = parser.parse_args()
    output = HERE / "results"
    output.mkdir(exist_ok=True)
    summarize(read_results(args.work), output)
    print(f"Summarized {LAST - FIRST + 1} trials in {output}")
