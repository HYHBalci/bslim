"""Check native refits and produce the paired scale-sweep report and figures."""

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from run_sweep import (HERE, ROOT, SCALES, SCENARIOS, batch_mean_mcse, direction_rule, prior_weights,
                       read_trial, weighted_quantiles, write_csv)


RESULTS = HERE / "results"
VALIDATION = ROOT / "tmp" / "bslim-scale-validation-20261211"
LABELS = {"aligned06": "Smooth 0.60", "aligned10": "Smooth 1.00", "weak005": "Weak 0.05",
          "weak022": "Weak 0.22", "rarebenefit": "Rare benefit", "rareharm": "Rare harm", "zero": "Exact zero"}


def load_csv(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return [{key: (None if value == "" else value if key == "scenario" else float(value))
                 for key, value in row.items()} for row in csv.DictReader(stream)]


def validate():
    comparisons = []
    for path in sorted(VALIDATION.glob("trial-*-scale-*-keep-2000.json")):
        native = json.loads(path.read_text())
        meta, h, raw = read_trial(native["trial"])
        scale = native["scale"]
        k = h.shape[1]
        native_raw = np.asarray(native["raw"])
        values = raw[:, :k] @ h.T
        native_values = native_raw[:, :k] @ h.T
        weights = prior_weights(raw, k, scale)
        mean = weights @ values
        native_mean = native_values.mean(axis=0)
        native_interval = np.quantile(native_values, [.025, .975], axis=0).T
        interval = weighted_quantiles(values, weights)
        mcse = batch_mean_mcse(raw, k, scale, values)
        # Native means use four chains divided into sixteen consecutive batches.
        batches = [native_values[batch].mean(axis=0)
                   for chain in np.split(np.arange(len(native_raw)), 4)
                   for batch in np.array_split(chain, 16)]
        native_mcse = np.std(batches, axis=0, ddof=1) / np.sqrt(len(batches))
        standardized = np.abs(mean - native_mean) / np.sqrt(mcse**2 + native_mcse**2)
        native_sd = native_values.std(axis=0)
        declared, direction = direction_rule(weights @ (values > 0))
        native_declared, native_direction = direction_rule(np.mean(native_values > 0, axis=0))
        comparisons.append({"trial": native["trial"], "scenario": meta["scenario"], "scale": scale,
                            "max_rhat": native["diagnostics"][0], "min_bulk": native["diagnostics"][1],
                            "min_tail": native["diagnostics"][2],
                            "mean_abs_difference": float(np.mean(np.abs(mean - native_mean))),
                            "max_abs_difference": float(np.max(np.abs(mean - native_mean))),
                            "max_difference_in_posterior_sd": float(np.max(np.abs(mean - native_mean) / native_sd)),
                            "max_difference_in_mcse": float(standardized.max()),
                            "mean_endpoint_difference": float(np.mean(np.abs(interval - native_interval))),
                            "max_endpoint_difference": float(np.max(np.abs(interval - native_interval))),
                            "fraction_declarations_different": float(np.mean((declared != native_declared) |
                                (declared & (direction != native_direction))))})
    required = {(trial, scale) for trial in range(7001, 7008) for scale in SCALES if scale != 1}
    assert required.issubset({(r["trial"], r["scale"]) for r in comparisons})
    assert all(r["max_rhat"] < 1.01 and min(r["min_bulk"], r["min_tail"]) > 400 for r in comparisons)
    write_csv(RESULTS / "native-validation.csv", comparisons)
    return comparisons


def figures(summary, differences):
    colors = ["#0072B2", "#56B4E9", "#009E73", "#D55E00", "#CC79A7", "#6E5728", "#4D4D4D"]
    plt.rcParams.update({"font.family": "serif", "font.serif": ["DejaVu Serif"], "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.alpha": .15, "legend.frameon": False,
                         "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))
    settings = [(summary, "mean_abs_change", 1, "Mean absolute CATE mean change", "Outcome units"),
                (summary, "width_change", 100, "Mean change in 95% interval width", "% relative to scale 1"),
                (summary, "fdr", 100, "Directional FDR", "% of declarations, averaged over trials"),
                (differences, "fdr", 100, "Paired change in directional FDR", "Percentage points relative to scale 1")]
    for ax, (source, key, multiplier, title, ylabel) in zip(axes.flat, settings):
        for scenario, color in zip(SCENARIOS, colors):
            rows = [r for r in source if r["scenario"] == scenario]
            ax.plot(SCALES, [r[key] * multiplier for r in rows], marker="o", color=color,
                    linewidth=1.6, markersize=4, label=LABELS[scenario])
        ax.set_xscale("log", base=2)
        ax.set_xticks(SCALES, [str(a).removesuffix(".0") for a in SCALES])
        ax.set_xlabel("Half-Cauchy scale")
        ax.set_ylabel(ylabel)
        ax.set_title(title, fontsize=11)
        ax.axvline(1, color="#888888", linewidth=.8, linestyle="--")
    axes[1, 0].axhline(5, color="#888888", linewidth=.8, linestyle=":")
    axes[1, 1].axhline(0, color="#888888", linewidth=.8)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, bbox_to_anchor=(.5, -.005))
    fig.suptitle("B-SLIM scale sensitivity on the same 350 trials", fontsize=14)
    fig.tight_layout(rect=(0, .08, 1, .95))
    fig.savefig(RESULTS / "scale-sweep.png", dpi=300, bbox_inches="tight")
    fig.savefig(RESULTS / "scale-sweep.pdf", bbox_inches="tight")
    plt.close(fig)


def report(summary, differences, trials, comparisons):
    by_key = {(r["scenario"], r["scale"]): r for r in summary}
    paired = {(r["scenario"], r["scale"]): r for r in differences}
    check = json.loads((RESULTS / "verification.json").read_text())
    texts = ["# B-SLIM half-Cauchy scale sweep", "",
             "Across the 350 paired trials, changing the scale has a modest average effect on the posteriors, "
             "with larger changes in some rare-subgroup trials. Increasing the scale from 1 to 8 changes a "
             "CATE posterior mean by 0.048 outcome units on average, or 0.158 baseline posterior SD, and "
             "increases mean profile-wise interval width by 7.3%. The largest single-profile mean change is "
             "0.575 outcome units, or 0.693 posterior SD, in rare-benefit trial 7138. That trial receives an "
             "additional native validation fit at scale 8.", "",
             "The directional FDR depends on the scenario and remains well above 5% in exact-zero and "
             "rare-benefit scenarios throughout the scale grid under the specified declaration rule. "
             "These FDR estimates concern declarations on the full reporting grid. The original top-20 "
             "interval coverage comparison is reported separately below.", "",
             "| Scale | Mean absolute CATE mean change | Change / baseline posterior SD | Mean width change | Profiles changing declaration |",
             "| ---: | ---: | ---: | ---: | ---: |"]
    for scale in SCALES:
        subset = [r for r in trials if r["scale"] == scale]
        means = {key: np.mean([r[key] for r in subset]) for key in (
            "mean_abs_change", "mean_change_in_sd", "width_change", "declaration_changes")}
        texts.append(f"| {scale:g} | {means['mean_abs_change']:.3f} | {means['mean_change_in_sd']:.3f} | "
                     f"{100*means['width_change']:+.1f}% | {100*means['declaration_changes']:.1f}% |")
    texts += ["", "Averages give equal weight to trials and equal weight to grid profiles within a trial.", "",
             "## Design and calculation", "",
             "The comparison uses all 350 issue #5 trials, with 400 patients per trial and 50 trials per scenario. "
             "The half-Cauchy scale on treatment slopes is 0.5, 1, 2, 4 or 8. The baseline uses two slopes, with a third "
             "slope in rare-subgroup scenarios. The archived joint posterior banks contain four chains with 1,000 or "
             "2,000 retained draws per chain, all passing the recorded convergence checks.", "",
             "Each alternative posterior is computed from the archived draws using the exact coefficient-prior "
             "density ratio after analytically integrating out every local scale. This preserves the full model’s "
             "posterior dependence on residual variance and the prognostic forest. The induced prior for CATE minus "
             "ATE has its widths multiplied by the half-Cauchy scale. The table measures how much the *posterior* changes.", "",
             "For $q=\\beta_j^2/(2\\sigma^2)$, the marginal coefficient density is proportional to "
             "$\\exp(q/a^2)E_1(q/a^2)/(a\\sigma)$. Multiply its ratio to the scale-1 density over slopes "
             "to obtain a draw’s weight. Numerical quadrature independently checked this identity. "
             "Weighted quantiles use cumulative weight centers rescaled to the sample endpoints, agreeing "
             "with ordinary type-7 quantiles at equal weights.", "",
             "Intervals are 95% equal-tailed intervals. Top-20 and bottom-20 nominations are frozen from scale 1. "
             "For FDR, each profile receives the direction with greater posterior sign probability. Declare the "
             "largest prefix of profiles with average posterior sign-error probability at most 5%. An erroneous "
             "direction or a declaration at a true zero counts as false. Trials with zero discoveries contribute "
             "zero FDP. Distinct grid profiles receive equal weight in the primary FDR. The CSVs also include "
             "population-weighted FDR and FDR for declaring a sign when its 95% interval excludes zero.", "",
             "## Posterior and interval sensitivity", "",
             "Changes are relative to scale 1 on identical trials and profiles. CATE changes average absolute "
             "changes in posterior means. Width changes average profile-wise proportional changes across the grid.", "",
             "| Scenario | Scale | CATE mean change | Change / baseline posterior SD | Interval endpoint change | Width change |",
             "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for scenario in SCENARIOS:
        for scale in SCALES:
            if scale == 1:
                continue
            r = by_key[scenario, scale]
            texts.append(f"| {LABELS[scenario]} | {scale:g} | {r['mean_abs_change']:.4f} | "
                         f"{r['mean_change_in_sd']:.3f} | {r['endpoint_change']:.4f} | {100*r['width_change']:+.1f}% |")
    texts += ["", "## Directional FDR and discoveries", "",
              "Cells show empirical directional FDR and mean number of declarations per trial. Each scenario "
              "contains 50 independent trials, so the scale comparison has limited precision for small FDR differences.", "",
              "| Scenario | Scale 0.5 | Scale 1 | Scale 2 | Scale 4 | Scale 8 |",
              "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for scenario in SCENARIOS:
        cells = [f"{100*by_key[scenario, a]['fdr']:.1f}% / {by_key[scenario, a]['discoveries']:.1f}" for a in SCALES]
        texts.append(f"| {LABELS[scenario]} | " + " | ".join(cells) + " |")
    texts += ["", "Paired differences in FDR from scale 1, with 95% Monte Carlo intervals from 10,000 "
              "whole-trial bootstrap resamples within each scenario, are shown below in percentage points.", "",
              "| Scenario | Scale 0.5 | Scale 2 | Scale 4 | Scale 8 |",
              "| --- | ---: | ---: | ---: | ---: |"]
    for scenario in SCENARIOS:
        cells = []
        for a in SCALES:
            if a == 1:
                continue
            r = paired[scenario, a]
            cells.append(f"{100*r['fdr']:+.2f} [{100*r['fdr_lo']:+.2f}, {100*r['fdr_hi']:+.2f}]")
        texts.append(f"| {LABELS[scenario]} | " + " | ".join(cells) + " |")
    texts += ["", "## Coverage and width on the frozen top 20", "",
              "Cells show FCR and mean interval width. The accompanying CSVs also report the frozen bottom 20 "
              "and every rare-subgroup profile. The archived top 20 contain zero rare-harm profiles.", "",
              "| Scenario | Scale 0.5 | Scale 1 | Scale 2 | Scale 4 | Scale 8 |",
              "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for scenario in SCENARIOS:
        cells = [f"{100*by_key[scenario, a]['top_fcr']:.1f}% / {by_key[scenario, a]['top_width']:.3f}" for a in SCALES]
        texts.append(f"| {LABELS[scenario]} | " + " | ".join(cells) + " |")
    texts += ["", "## Numerical validation", "",
              f"Scale 1 reproduced the archived coefficient draws exactly in trial 7001. The scorer reproduced "
              f"the archived interval endpoints with maximum discrepancy {check['baseline_endpoint_error']:.3g}. "
              f"The minimum importance-weight ESS over all trial/scale combinations was {check['minimum_weight_ess']:.0f}; "
              f"the largest normalized weight was {check['maximum_weight']:.4f}. This ESS measures weight concentration, "
              "with serial dependence assessed separately through the original chain diagnostics and batch means.", "",
              "Fresh native fits covered the first trial in every scenario at all four alternative scales, "
              "plus trial 7138 at scale 8, which has both the lowest weight ESS and the largest posterior mean "
              "change. Each fit used four chains with 2,000 retained draws. A research wrapper reparameterizes "
              "$\\beta=a b$, $\\lambda=a L$ within the native treatment transition and transforms its output back. "
              "The forest receives the original covariates. The residual variance update uses the transformed "
              "coefficients and local scales, preserving its conditional distribution.", "",
              f"All {len(comparisons)} reference fits passed Rhat < 1.01 and bulk/tail ESS > 400. "
              f"Across these comparisons, the largest discrepancy in a posterior mean was "
              f"{max(r['max_abs_difference'] for r in comparisons):.4f} outcome units, or at most "
              f"{max(r['max_difference_in_posterior_sd'] for r in comparisons):.3f} posterior SD. "
              "Full comparisons are in [native-validation.csv](native-validation.csv). "
              "Bootstrap intervals condition on the archived posterior banks. The native comparisons and "
              "batch-mean errors assess Monte Carlo variation in those posterior calculations separately.", "",
              "## Files and reproduction", "",
              "- [Comparison figure](scale-sweep.png) and [vector PDF](scale-sweep.pdf)",
              "- [Scenario results](scenario-results.csv), [paired differences](paired-differences.csv) "
              "and [trial-level metrics](trial-metrics.csv)",
              "- [Profile posterior summaries](profile-posteriors.csv.gz) and [calculation checks](verification.json)",
              "", "Run `run_sweep.py`, then `summarize_sweep.py`, with NumPy, SciPy and Matplotlib available. "
              "The scripts use the original checkpoints in `tmp/mark-eb-issue-5`. Run `validate_native.R` with "
              "comma-separated trial IDs, scales and a retained-draw count to reproduce native comparisons. "
              "The pinned native installation and source checkout are also required for those reference fits.", ""]
    (RESULTS / "README.md").write_text("\n".join(texts), encoding="utf-8")
    print(json.dumps({"validation_fits": len(comparisons),
                      "maximum_mean_difference": max(r["max_abs_difference"] for r in comparisons),
                      "maximum_mean_difference_in_mcse": max(r["max_difference_in_mcse"] for r in comparisons)}, indent=2))


def main():
    summary = load_csv(RESULTS / "scenario-results.csv")
    differences = load_csv(RESULTS / "paired-differences.csv")
    trials = load_csv(RESULTS / "trial-metrics.csv")
    comparisons = validate()
    figures(summary, differences)
    report(summary, differences, trials, comparisons)


if __name__ == "__main__":
    main()
