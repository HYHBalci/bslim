"""Pair the projected and constant-width updates with the original issue #5 results."""

import argparse
import csv
import gzip
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "mark-eb"))
from summarize import BOOTSTRAPS, SCENARIOS, monte_carlo, transition, with_prefix, write_rows

from projected_update import FIRST, HERE, LAST, MIN_SD, NATIVE_WORK, NEW_METHODS, PROTOCOL, WORK


PROJECTED, CONSTANT = NEW_METHODS
METHODS = ("ordinary", PROJECTED, CONSTANT, "continuous", "exact_zero", "tolerance")
LABELS = ("Ordinary B-SLIM", "Projected slab", "Constant slab", "Earlier continuous EB",
          "Earlier exact-zero EB", "Full-grid tolerance")
SCENARIO_LABELS = ("Smooth 0.60", "Smooth 1.00", "Weak 0.05", "Weak 0.22", "Rare benefit", "Rare harm", "Exact zero")
PAIRS = ((PROJECTED, CONSTANT), (PROJECTED, "ordinary"), (PROJECTED, "continuous"),
         (PROJECTED, "exact_zero"), (PROJECTED, "tolerance"), (CONSTANT, "ordinary"))


def load_trials(work, original):
    trials = []
    for i in range(FIRST, LAST + 1):
        new = json.loads((work / f"projected-{i:04}.json").read_bytes())
        old = json.loads((original / f"eb-{i:03}.json").read_bytes())
        for field in ("id", "scenario", "profile", "truth", "rare"):
            if old[field] != new[field]:
                raise ValueError(f"Original and projected run differ on {field} in trial {i}")
        if (new["protocol"] != PROTOCOL or old["protocol"] != 1 or new["id"] != i
                or new["scenario"] != SCENARIOS[(i - FIRST) % len(SCENARIOS)]
                or len(new["profile"]) != 20 or len(set(new["profile"])) != 20
                or not old["diagnostics"]["mcmc_pass"]):
            raise ValueError(f"Invalid paired trial {i}")
        trials.append(new | {"intervals": old["intervals"] | new["intervals"]})
    return trials


def winning_run(trial, method):
    record = trial["fits"].get(method, {})
    return record["starts"][record["winner"]] if "winner" in record else None


def fit_diagnostics(trials):
    records = []
    for t in trials:
        g = t["geometry"]
        for method in NEW_METHODS:
            fit = t["fits"].get(method, {})
            for j, run in enumerate(fit.get("starts", [{}])):
                final = run["trace"][-1] if run else {}
                winner = j == fit.get("winner")
                records.append({"trial": t["id"], "scenario": t["scenario"], "method": method,
                                "start_spike_weight": run["start"][0] if run else None,
                                "start_slab_sd": run["start"][1] if run else None,
                                "winner": winner, "converged": run.get("converged"),
                                "iterations": run.get("iterations"), "spike_weight": final.get("spike_weight"),
                                "slab_sd": final.get("slab_sd"), "log_evidence": final.get("log_evidence"),
                                "prior_cdf_window": final.get("ks_window"), "evidence_window": final.get("evidence_window"),
                                "sd_at_floor": bool(run) and final["spike_weight"] < 1 and abs(final["slab_sd"] - MIN_SD) < 1e-8,
                                "training_k_median": g["training_k_median"], "training_k_max": g["training_k_max"],
                                "training_rare_k_median": g.get("training_rare_k_median"),
                                "training_other_k_median": g.get("training_other_k_median"),
                                "point_intervals": sum(lo == hi for lo, hi in t["intervals"][method]) if winner else None,
                                "error": fit.get("error")})
    return records


def comparisons(trials):
    estimates, pairs, selected, strata = [], [], [], []
    rng = np.random.default_rng(5152700)
    for s in SCENARIOS:
        members = [t for t in trials if t["scenario"] == s]
        truth = np.asarray([t["truth"] for t in members])
        rare = np.asarray([t["rare"] for t in members], dtype=bool)
        bounds = {m: np.asarray([t["intervals"].get(m, np.full((20, 2), np.nan)) for t in members]) for m in METHODS}
        available = {m: np.isfinite(b).all(axis=(1, 2)) for m, b in bounds.items()}
        complete = np.logical_and.reduce(list(available.values()))
        selected_converged = np.array([all((winning_run(t, m) or {}).get("converged", False) for m in NEW_METHODS)
                                       for t in members])
        miss = {m: (truth < b[:, :, 0]) | (truth > b[:, :, 1]) for m, b in bounds.items()}
        widths = {m: b[:, :, 1] - b[:, :, 0] for m, b in bounds.items()}
        for m in METHODS:
            if np.any(widths[m][available[m]] < 0):
                raise ValueError(f"Reversed or invalid bounds in {s} for {m}")
        for i, t in enumerate(members):
            for j, key in enumerate(t["profile"]):
                for m, b in bounds.items():
                    lo, hi = b[i, j]
                    selected.append({"id": t["id"], "scenario": s, "profile": key, "rank": j + 1,
                                     "true_cate": truth[i, j], "rare": int(rare[i, j]),
                                     "projected_k": t["geometry"]["selected_k"][j], "method": m,
                                     "lower": float(lo) if available[m][i] else None,
                                     "upper": float(hi) if available[m][i] else None,
                                     "miss": int(miss[m][i, j]) if available[m][i] else None})

        for analysis, eligible in (("primary", complete), ("both_new_loops_converged", complete & selected_converged)):
            n = int(eligible.sum())
            indices = rng.integers(0, n, size=(BOOTSTRAPS, n)) if n else np.empty((0, 0), dtype=int)
            for m in METHODS:
                fcr = miss[m][eligible].mean(axis=1)
                width = widths[m][eligible].mean(axis=1)
                estimates.append({"scenario": s, "analysis": analysis, "method": m, "paired_trials": n,
                                  "planned_trials": len(members), "unavailable": int((~available[m]).sum()),
                                  **with_prefix("fcr", monte_carlo(fcr, indices)),
                                  **with_prefix("width", monte_carlo(width, indices)),
                                  "all_trials_fcr_min": float(fcr.sum() / len(members)),
                                  "all_trials_fcr_max": float((fcr.sum() + len(members) - n) / len(members)),
                                  "zero_miss_upper_bound": 1 - .05 ** (1 / n) if n and not fcr.any() else None})
            for m, control in PAIRS:
                a, b = miss[m][eligible], miss[control][eligible]
                rescues, new_misses = transition(a, b)
                delta = (a.mean(axis=1) - b.mean(axis=1))
                np.testing.assert_allclose(delta, (new_misses - rescues) / 20, atol=1e-12)
                pairs.append({"scenario": s, "analysis": analysis, "method": m, "reference": control,
                              "paired_trials": n, "rescues": int(rescues.sum()), "new_misses": int(new_misses.sum()),
                              **with_prefix("fcr_delta", monte_carlo(delta, indices)),
                              **with_prefix("width_delta", monte_carlo((widths[m] - widths[control])[eligible].mean(axis=1), indices))})
            if analysis != "primary":
                continue
            for label, mask in (("rare", rare), ("weak_nonzero", (0 < abs(truth)) & (abs(truth) <= .25)),
                                ("exact_zero", truth == 0)):
                chosen = mask[eligible]
                count = chosen.sum(axis=1)
                if not count.sum():
                    continue
                boot_count = count[indices].sum(axis=1)
                present = boot_count > 0
                for m in METHODS:
                    covered = (chosen & ~miss[m][eligible]).sum(axis=1)
                    low, high = np.quantile(covered[indices[present]].sum(axis=1) / boot_count[present], [.025, .975])
                    strata.append({"scenario": s, "stratum": label, "method": m, "nominated": int(count.sum()),
                                   "trials_with_nominations": int(np.count_nonzero(count)),
                                   "coverage": float(covered.sum() / count.sum()),
                                   "coverage_low": float(low), "coverage_high": float(high)})
    return estimates, pairs, selected, strata


def report(output, estimates, pairs, trials, diagnostics):
    primary = {(r["scenario"], r["method"]): r for r in estimates if r["analysis"] == "primary"}
    lookup = {(r["scenario"], r["reference"]): r for r in pairs if r["analysis"] == "primary" and r["method"] == PROJECTED}
    checked = json.loads((output / "verification.json").read_bytes())["native"]
    compared = sum(primary[s, PROJECTED]["paired_trials"] for s in SCENARIOS)
    lines = ["# Mark's update with the projected spike-and-slab prior", "",
             "## Check against the sketch", "",
             "The replacement prior combines an exact zero spike with a centered Gaussian slab with variance `s² k_i`. "
             "The treatment intercept is included in the replacement block. The participant-standardized design gives "
             "`k_i = 1 + sum of squared standardized covariates` for the isotropic slab. Both mixture parameters are learned "
             "in each trial by Mark's update, sample, and maximum-likelihood refit loop. The constant-width comparator "
             "uses the same two-component family and the same bounds on `s`, with `k_i = 1`.", "",
             f"The independent native verification differed by at most {checked['fixed_prior_max_endpoint_error']:.6f} outcome units "
             f"for the fixed-prior endpoints and {checked['fixed_prior_max_atom_probability_error']:.7f} in posterior atom probability.", "",
             "## FCR and width on the same nominations", "",
             f"The comparison used {compared} of {len(trials)} archived trials, with 20 identical nominations per trial. "
             "Cells show observed FCR / mean interval width. FCR averages the fraction of reported intervals missing the true CATE across trials.", "",
             "| Scenario | " + " | ".join(LABELS) + " |", "| --- | " + " | ".join(["---:"] * len(METHODS)) + " |"]
    for s, label in zip(SCENARIOS, SCENARIO_LABELS):
        cells = []
        for m in METHODS:
            r = primary[s, m]
            cells.append(f"{100*r['fcr_mean']:.1f}% / {r['width_mean']:.3f}" if r["fcr_mean"] is not None else "Unavailable")
        lines.append("| " + " | ".join([label, *cells]) + " |")

    delta = lookup["rarebenefit", CONSTANT]
    rare = [t["geometry"] for t in trials if t["scenario"] == "rarebenefit"]
    lines += ["", "## Effect of the projection", "",
              f"In rare-benefit trials, median within-trial `k_i` was {np.median([r['training_rare_k_median'] for r in rare]):.2f} "
              f"for rare participants and {np.median([r['training_other_k_median'] for r in rare]):.2f} for the other participants."]
    if delta["fcr_delta_mean"] is not None:
        lines += [f"The projected slab changed rare-benefit FCR by {100*delta['fcr_delta_mean']:+.1f} percentage points "
                  f"relative to the constant slab (95% trial-bootstrap interval {100*delta['fcr_delta_low']:+.1f} to "
                  f"{100*delta['fcr_delta_high']:+.1f}) and mean width by {delta['width_delta_mean']:+.3f}. "
                  f"Across their paired rare-benefit reports it rescued {delta['rescues']} misses and introduced {delta['new_misses']}."]
    n_harm = sum(sum(t["rare"]) for t in trials if t["scenario"] == "rareharm")
    weak_points = sum(r["point_intervals"] for r in diagnostics if r["winner"] and r["method"] == PROJECTED
                      and r["scenario"] == "weak005")
    lines += [f"The rare-harm scenario had {n_harm} nominations from its rare stratum.",
              f"In the weak 0.05 scenario, {weak_points} of the projected intervals were `[0, 0]`. "
              "Each of those intervals missed the true effect.", "", "## Fit diagnostics", ""]
    for method, name in ((PROJECTED, "Projected slab"), (CONSTANT, "Constant slab")):
        chosen = [r for r in diagnostics if r["method"] == method and r["winner"]]
        cap = sum(not r["converged"] for r in chosen)
        floor = sum(r["sd_at_floor"] for r in chosen)
        pure = sum(r["spike_weight"] == 1 for r in chosen)
        failures = len(trials) - len(chosen)
        lines.append(f"- {name} reached the cap in {cap} trials, had {failures} numerical failures, used the slab SD floor in "
                     f"{floor} identified fits, and estimated an all-spike prior in {pure} trials.")
    sensitivity_path = output / "sensitivity.json"
    if sensitivity_path.is_file():
        success = [r for r in json.loads(sensitivity_path.read_bytes()) if "error" not in r]
        if success:
            max_fixed = max(r["fixed_prior_max_endpoint_shift"] for r in success)
            max_refit = max(r["refitted_max_endpoint_shift"] for r in success)
            changes = sum(r["coverage_changes"] for r in success)
            lines += ["", f"The 256-draw finer-grid check covered {len(success)} refits. The largest fixed-prior endpoint shift was "
                      f"{max_fixed:.4f}, the largest refitted shift was {max_refit:.4f}, and {changes} of {20*len(success)} "
                      "assessed coverage outcomes changed."]
    sampling_path = output / "sampling_refits_by_scenario.csv"
    if sampling_path.is_file():
        with sampling_path.open(newline="", encoding="utf-8") as file:
            sampling = list(csv.DictReader(file))
        lines += ["", "The 256-draw repeat on the primary grid includes every trial. The cells show FCR / mean width "
                  "for the higher-draw refits.", "",
                  "| Scenario | Projected slab | Constant slab |", "| --- | ---: | ---: |"]
        for scenario, label in zip(SCENARIOS, SCENARIO_LABELS):
            cells = [f"{100*float(r['higher_draw_fcr']):.1f}% / {float(r['higher_draw_width']):.3f}" for r in sampling
                     if r["scenario"] == scenario]
            lines.append("| " + " | ".join([label, *cells]) + " |")
        delta_fcr = max(abs(float(r['higher_draw_fcr']) - float(r['primary_fcr'])) for r in sampling)
        delta_width = max(abs(float(r['higher_draw_width']) - float(r['primary_width'])) for r in sampling)
        lines += ["", f"Across these method and scenario means the largest FCR shift was {100*delta_fcr:.1f} percentage points "
                  f"and the largest width shift was {delta_width:.3f} outcome units."]
    lines += ["", "The CSV files include paired trial-bootstrap Monte Carlo intervals and the subset where both new loops "
              "converged. The reported intervals condition on the fitted mixture. In a trial the participant CATEs are dependent "
              "contrasts of the same original treatment model.", "", "## Reproduce", "",
              "Run these from the stochtree root with NumPy and SciPy installed and the original issue #5 checkpoints available.", "",
              "```text", *[f"python research/sechidis-comparison-2026-12-07/mark-eb-projected/{cmd}" for cmd in (
                  "verify_projected.py", "run_projected.py score", "run_projected.py sensitivity", "check_sampling.py",
                  "compare_projected.py")],
              "```", ""]
    (output / "comparison.md").write_text("\n".join(lines), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, default=WORK)
    parser.add_argument("--original-work", type=Path, default=NATIVE_WORK)
    args = parser.parse_args()
    trials = load_trials(args.work, args.original_work)
    output = HERE / "results"
    estimates, pairs, selected, strata = comparisons(trials)
    diagnostics = fit_diagnostics(trials)
    for name, rows in (("comparison.csv", estimates), ("paired_differences.csv", pairs),
                       ("selected_intervals.csv.gz", selected), ("stratum_coverage.csv", strata),
                       ("prior_fits.csv", diagnostics)):
        write_rows(output / name, rows)
    with gzip.open(output / "parameter_trajectories.jsonl.gz", "wt", encoding="utf-8") as file:
        for t in trials:
            file.write(json.dumps({k: t[k] for k in ("id", "scenario", "fits", "geometry")}, allow_nan=False) + "\n")
    report(output, estimates, pairs, trials, diagnostics)
    print(f"Compared {len(trials)} original trials on {len(selected)} paired interval rows.")


if __name__ == "__main__":
    main()
