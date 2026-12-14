"""Score fresh B-SLIM MCMC fits using ordinary empirical posterior summaries."""

import argparse
import csv
import gzip
import json
from pathlib import Path
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import gaussian_kde

from run_sweep import HERE, ROOT, SCALES, SCENARIOS, bootstrap_summary, direction_rule, discovery_metrics, write_csv


WORK = ROOT / "tmp" / "bslim-full-scale-refits-20261211"
ARCHIVE = ROOT / "tmp" / "mark-eb-issue-5"
OUTPUT = HERE / "full-refit-results"
LABELS = {"aligned06": "Smooth 0.60", "aligned10": "Smooth 1.00", "weak005": "Weak 0.05",
          "weak022": "Weak 0.22", "rarebenefit": "Rare benefit", "rareharm": "Rare harm", "zero": "Exact zero"}


def load_fit(trial, scale):
    path = WORK / f"fit-{trial}-scale-{scale:g}.json"
    meta = json.loads(path.read_text())
    raw = np.fromfile(path.with_suffix(".bin"), dtype="<f8").reshape((-1, meta["ncols"]), order="F")
    assert meta["valid"] and meta["trial"] == trial and meta["scale"] == scale
    assert len(raw) == 4 * meta["keep"] and np.isfinite(raw).all()
    return meta, raw


def posterior(raw, h, population):
    k = h.shape[1]
    values = raw[:, :k] @ h.T
    delta = values - (values @ population)[:, None]
    batches = [values[batch].mean(axis=0) for chain in np.split(np.arange(len(raw)), 4)
               for batch in np.array_split(chain, 16)]
    probability = np.mean(values > 0, axis=0)
    declared, direction = direction_rule(probability)
    return {"mean": values.mean(axis=0), "sd": values.std(axis=0, ddof=1),
            "interval": np.quantile(values, [.025, .975], axis=0).T,
            "probability": probability, "declared": declared, "direction": direction,
            "delta_mean": delta.mean(axis=0), "delta_interval": np.quantile(delta, [.025, .975], axis=0).T,
            "mean_mcse": np.std(batches, axis=0, ddof=1) / np.sqrt(len(batches)),
            "beta_mean": raw[:, :k].mean(axis=0)}


def score_trial(trial):
    original = json.loads((ARCHIVE / f"fit-{trial}.json").read_text())
    h, population, truth = (np.asarray(original[key]) for key in ("H", "w", "truth"))
    baseline_meta, baseline_raw = load_fit(trial, 1)
    baseline = posterior(baseline_raw, h, population)
    k = h.shape[1]
    original_raw = np.fromfile(ARCHIVE / f"fit-{trial}.bin", dtype="<f8").reshape(
        (-1, original["ncols"]), order="F")
    original_mean = original_raw[:, :k].mean(axis=0) @ h.T
    top = np.asarray(original["selected"]) - 1
    bottom = np.argsort(original_mean, kind="stable")[:20]
    rare = h[:, -1] == 1 if original["scenario"] in ("rarebenefit", "rareharm") else np.zeros(len(h), bool)
    rows, profiles = [], []
    for scale in SCALES:
        meta, raw = load_fit(trial, scale)
        result = baseline if scale == 1 else posterior(raw, h, population)
        interval = result["interval"]
        fcr = (truth < interval[:, 0]) | (truth > interval[:, 1])
        width = interval[:, 1] - interval[:, 0]
        changes = (result["declared"] != baseline["declared"]) | (
            result["declared"] & (result["direction"] != baseline["direction"]))
        metrics = {"trial": trial, "scenario": original["scenario"], "scale": scale,
                   "retained_per_chain": meta["keep"], "max_rhat": meta["diagnostics"][0],
                   "min_bulk_ess": meta["diagnostics"][1], "min_tail_ess": meta["diagnostics"][2],
                   "nuisance_max_rhat": meta["nuisance_diagnostics"][0],
                   "nuisance_min_bulk_ess": meta["nuisance_diagnostics"][1],
                   "nuisance_min_tail_ess": meta["nuisance_diagnostics"][2],
                   "mean_abs_change": float(np.mean(np.abs(result["mean"] - baseline["mean"]))),
                   "max_abs_change": float(np.max(np.abs(result["mean"] - baseline["mean"]))),
                   "mean_change_in_sd": float(np.mean(np.abs(result["mean"] - baseline["mean"]) / baseline["sd"])),
                   "max_change_in_sd": float(np.max(np.abs(result["mean"] - baseline["mean"]) / baseline["sd"])),
                   "endpoint_change": float(np.mean(np.abs(interval - baseline["interval"]))),
                   "width_change": float(np.mean(width / np.diff(baseline["interval"], axis=1)[:, 0] - 1)),
                   "delta_mean_change": float(np.mean(np.abs(result["delta_mean"] - baseline["delta_mean"]))),
                   "delta_endpoint_change": float(np.mean(np.abs(result["delta_interval"] - baseline["delta_interval"]))),
                   "sign_probability_change": float(np.mean(np.abs(result["probability"] - baseline["probability"]))),
                   "declaration_changes": float(changes.mean()),
                   "mean_mcse": float(result["mean_mcse"].mean()),
                   "top_fcr": float(fcr[top].mean()), "top_width": float(width[top].mean()),
                   "bottom_fcr": float(fcr[bottom].mean()), "bottom_width": float(width[bottom].mean()),
                   "grid_fcr": float(fcr.mean()), "grid_width": float(width.mean()),
                   "population_fcr": float(population @ fcr),
                   "rare_fcr": float(fcr[rare].mean()) if rare.any() else None,
                   "rare_width": float(width[rare].mean()) if rare.any() else None,
                   "rare_mean_change": float(np.mean(np.abs(result["mean"][rare] - baseline["mean"][rare]))) if rare.any() else None}
        calls_from_interval = (interval[:, 0] > 0) | (interval[:, 1] < 0)
        metrics["interval_exclusion_fdr"] = float(np.mean((result["direction"] * truth <= 1e-10)[
            calls_from_interval])) if calls_from_interval.any() else 0.0
        metrics.update(discovery_metrics(result["declared"], result["direction"], truth, population, rare))
        for j in range(4):
            metrics[f"beta{j}_mean"] = float(result["beta_mean"][j]) if j < k else None
            metrics[f"beta{j}_change"] = float(result["beta_mean"][j] - baseline["beta_mean"][j]) if j < k else None
        rows.append(metrics)
        for i in range(len(h)):
            profiles.append({"trial": trial, "scenario": original["scenario"], "scale": scale,
                             "profile": i + 1, "truth": float(truth[i]), "population_weight": float(population[i]),
                             "rare": int(rare[i]), "top20": int(i in top), "bottom20": int(i in bottom),
                             "mean": float(result["mean"][i]), "sd": float(result["sd"][i]),
                             "lower": float(interval[i, 0]), "upper": float(interval[i, 1]),
                             "probability_positive": float(result["probability"][i]),
                             "delta_mean": float(result["delta_mean"][i]),
                             "delta_lower": float(result["delta_interval"][i, 0]),
                             "delta_upper": float(result["delta_interval"][i, 1]),
                             "declared_direction": int(result["declared"][i] * result["direction"][i]),
                             "mean_change": float(result["mean"][i] - baseline["mean"][i]),
                             "mean_mcse": float(result["mean_mcse"][i])})
    return {"trial": trial, "metrics": rows, "profiles": profiles}


def make_figure(summary):
    colors = ["#0072B2", "#56B4E9", "#009E73", "#D55E00", "#CC79A7", "#6E5728", "#4D4D4D"]
    plt.rcParams.update({"font.family": "serif", "font.serif": ["DejaVu Serif"], "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.alpha": .15, "legend.frameon": False, "pdf.fonttype": 42})
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))
    panels = [("mean_abs_change", 1, "CATE posterior mean change", "Mean absolute change in outcome units"),
              ("width_change", 100, "95% credible interval width change", "% relative to scale 1"),
              ("top_fcr", -100, "Coverage on the same top 20", "Coverage (%)"),
              ("fdr", 100, "Directional FDR on the full grid", "FDR (%)")]
    for ax, (key, multiplier, title, ylabel) in zip(axes.flat, panels):
        for scenario, color in zip(SCENARIOS, colors):
            subset = [r for r in summary if r["scenario"] == scenario]
            y = np.array([r[key] for r in subset]) * multiplier
            if key == "top_fcr":
                y += 100
            ax.plot(SCALES, y, marker="o", color=color, linewidth=1.6, markersize=4, label=LABELS[scenario])
        ax.set_xscale("log", base=2)
        ax.set_xticks(SCALES, [f"{s:g}" for s in SCALES])
        ax.set_xlabel("Half-Cauchy scale")
        ax.set_ylabel(ylabel)
        ax.set_title(title, fontsize=11)
        ax.axvline(1, color="#888888", linewidth=.8, linestyle="--")
    axes[1, 0].axhline(95, color="#888888", linewidth=.8, linestyle=":")
    axes[1, 1].axhline(5, color="#888888", linewidth=.8, linestyle=":")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, bbox_to_anchor=(.5, -.005))
    fig.suptitle("Full B-SLIM refits on the same 350 datasets", fontsize=14)
    fig.tight_layout(rect=(0, .08, 1, .95))
    fig.savefig(OUTPUT / "full-refit-sweep.png", dpi=300, bbox_inches="tight")
    fig.savefig(OUTPUT / "full-refit-sweep.pdf", bbox_inches="tight")
    plt.close(fig)


def make_posterior_examples():
    # Fixed reporting profiles at x1=x2=1, with C=1 in the rare-benefit example.
    examples = ((7001, "Smooth 0.60"), (7003, "Weak 0.05"), (7138, "Rare benefit"))
    colors = {0.5: "#0072B2", 1: "#333333", 2: "#009E73", 4: "#D55E00", 8: "#CC79A7"}
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.5))
    for ax, (trial, label) in zip(axes, examples):
        original = json.loads((ARCHIVE / f"fit-{trial}.json").read_text())
        h = np.asarray(original["H"])[-1]
        samples = {scale: load_fit(trial, scale)[1][:, :len(h)] @ h for scale in SCALES}
        low = min(np.quantile(draws, .001) for draws in samples.values())
        high = max(np.quantile(draws, .999) for draws in samples.values())
        padding = (high - low) * .1
        points = np.linspace(low - padding, high + padding, 400)
        bandwidth = np.std(samples[1], ddof=1) * len(samples[1])**(-.2)
        for scale in SCALES:
            density = gaussian_kde(samples[scale], bw_method=bandwidth / np.std(samples[scale], ddof=1))
            ax.plot(points, density(points), color=colors[scale], linewidth=2 if scale == 1 else 1.5,
                    label=f"Scale {scale:g}")
        ax.axvline(original["truth"][-1], color="#777777", linestyle=":", linewidth=1)
        ax.set_title(f"{label}, trial {trial}", fontsize=11)
        ax.set_xlabel("CATE (outcome units)")
    axes[0].set_ylabel("Posterior density")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=5, bbox_to_anchor=(.5, -.01))
    fig.tight_layout(rect=(0, .13, 1, 1))
    fig.savefig(OUTPUT / "posterior-examples.png", dpi=300, bbox_inches="tight")
    fig.savefig(OUTPUT / "posterior-examples.pdf", bbox_inches="tight")
    plt.close(fig)


def make_report(rows, summary, differences):
    lookup = {(r["scenario"], r["scale"]): r for r in summary}
    verification = json.loads((OUTPUT / "verification.json").read_text())
    retained_counts = ", ".join(f"{count:,} fits with {int(length):,}" for length, count in
                                verification["retained_per_chain_counts"].items() if count)
    texts = ["# Full B-SLIM refits across half-Cauchy scales", "",
             "All 350 original datasets were fitted from fresh initial states at each of five scales, "
             "giving 1,750 complete B-SLIM fits. Each dataset contains 400 randomized patients. "
             "The half-Cauchy slope scales are 0.5, 1, 2, 4 and 8. Every fit updates the prognostic "
             "forest, treatment coefficients, local scales and residual variance through MCMC.", "",
             "The research C++ kernel introduces `local_prior_scale` in the half-Cauchy auxiliary "
             "update. Its inverse-gamma rate is `1 / local_prior_scale^2 + 1 / lambda_j^2`. "
             "The R fitting driver passes that value into every treatment update. Posterior means, "
             "probabilities and quantiles below use ordinary averages and quantiles of the fresh chains.", "",
             f"Each fit uses four chains and 500 burn-in iterations. Retained draws per chain comprise "
             f"{retained_counts}. Certification checks rank-normalized and "
             "folded split Rhat < 1.01 and bulk/tail ESS > 400 for coefficients and the CATE contrasts "
             "on the reporting profiles. Diagnostics on log local scales and log "
             "residual variance are also saved. The native source pin is "
             "`5ea43eeffcbd8efc387eb485b71f88f854be5e59`.", "",
             f"The local-scale/residual-variance diagnostic maximum Rhat is "
             f"{verification['nuisance_max_rhat']:.3f}. "
             f"{verification['nuisance_rhat_flag_count']} fits have a nuisance Rhat above 1.01. "
             "These nuisance diagnostics are reported separately from the coefficient/CATE stopping rule. "
             "Longer runs completed during the local-scale checks are retained in the final analysis.", "",
             "## Average posterior changes from scale 1", "",
             "Averages give equal weight to trials and equal weight to reporting profiles within a trial.", "",
             "| Scale | Absolute CATE mean change | Change / baseline posterior SD | Interval endpoint change | Width change |",
             "| ---: | ---: | ---: | ---: | ---: |"]
    for scale in SCALES:
        subset = [r for r in rows if r["scale"] == scale]
        mean = {key: np.mean([r[key] for r in subset]) for key in (
            "mean_abs_change", "mean_change_in_sd", "endpoint_change", "width_change")}
        texts.append(f"| {scale:g} | {mean['mean_abs_change']:.4f} | {mean['mean_change_in_sd']:.3f} | "
                     f"{mean['endpoint_change']:.4f} | {100*mean['width_change']:+.1f}% |")
    for key, title, description in (
        ("top_fcr", "Coverage of 95% intervals on the same top 20", "The original scale-1 top-20 nomination identities are frozen across all scales. Values are 100% minus trial-averaged FCR."),
        ("fdr", "Directional FDR on the full reporting grid", "Choose each profile's more probable sign and declare the largest prefix with mean posterior sign-error probability at most 5%. A wrong sign or a declaration at a true zero counts as false. Trials with zero declarations contribute zero FDP."),
        ("top_width", "Mean interval width on the same top 20", "Widths are in the simulated outcome units.")):
        texts += ["", f"## {title}", "", description, "",
                  "| Scenario | Scale 0.5 | Scale 1 | Scale 2 | Scale 4 | Scale 8 |",
                  "| --- | ---: | ---: | ---: | ---: | ---: |"]
        for scenario in SCENARIOS:
            vals = [lookup[scenario, scale][key] for scale in SCALES]
            cells = [f"{100*(1-value):.1f}%" if key == "top_fcr" else
                     f"{100*value:.1f}%" if key == "fdr" else f"{value:.3f}" for value in vals]
            texts.append(f"| {LABELS[scenario]} | " + " | ".join(cells) + " |")
    texts += ["", "The rare-harm top-20 list contains zero rare-harm profiles. The CSVs therefore also "
              "include coverage, width and detection rates on all rare profiles and on the frozen bottom 20. "
              "The primary FDR counts distinct reporting profiles equally. Population-weighted FDR and "
              "the FDR of declaring a sign whenever a 95% interval excludes zero are saved separately.", "",
              "Each scenario has 50 independent trials. Paired 95% Monte Carlo intervals use 10,000 "
              "whole-trial bootstrap resamples within scenario. They condition on the simulated "
              "posterior calculations, whose MCMC diagnostics and batch-mean standard errors are saved separately.", "",
              "## Output and reproduction", "",
              "- [Figure](full-refit-sweep.png) and [vector PDF](full-refit-sweep.pdf)",
              "- [Example posterior densities](posterior-examples.png) and [vector PDF](posterior-examples.pdf). "
              "The fixed profiles have x1=x2=1 and C=1 in the rare-benefit example. Dotted lines show true CATEs.",
              "- [Scenario results](scenario-results.csv), [paired differences](paired-differences.csv) "
              "and [every trial/scale result](trial-metrics.csv)",
              "- [Profile posterior summaries](profile-posteriors.csv.gz) and [verification](verification.json)", "",
              "Run `build_native_scale.R` once, then `run_full_refits.py` and `score_full_refits.py`. "
              "The fit driver resumes from completed checkpoints in `tmp/bslim-full-scale-refits-20261211`. "
              "It regenerates each original dataset using the archived seed and checks its design "
              "and truth against the archive. The scale-1 draws are compared with the archived "
              "draws along each chain's shared prefix. All 350 baseline prefix comparisons agree to "
              "within 1e-12, including fits whose chains were extended.", ""]
    (OUTPUT / "README.md").write_text("\n".join(texts), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--watch", action="store_true")
    args = parser.parse_args()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    pending = set(range(7001, 7351))
    for trial in list(pending):
        cached = WORK / f"scored-{trial}.json.gz"
        current = cached.exists() and all(
            (WORK / f"fit-{trial}-scale-{scale:g}.json").exists() and
            (WORK / f"fit-{trial}-scale-{scale:g}.json").stat().st_mtime <= cached.stat().st_mtime
            for scale in SCALES)
        if current:
            pending.remove(trial)
    while pending:
        ready = [trial for trial in sorted(pending) if all(
            (WORK / f"fit-{trial}-scale-{scale:g}.json").exists() for scale in SCALES)]
        for trial in ready:
            result = score_trial(trial)
            with gzip.open(WORK / f"scored-{trial}.json.gz", "wt", encoding="utf-8") as stream:
                json.dump(result, stream, allow_nan=False)
            pending.remove(trial)
        if ready:
            print(f"Scored full refits for {350-len(pending)}/350 datasets", flush=True)
        if pending and not args.watch:
            raise RuntimeError(f"Fresh fits missing for {len(pending)} datasets")
        if pending:
            time.sleep(15)
    rows = []
    with gzip.open(OUTPUT / "profile-posteriors.csv.gz", "wt", newline="", encoding="utf-8") as stream:
        writer = None
        for trial in range(7001, 7351):
            with gzip.open(WORK / f"scored-{trial}.json.gz", "rt", encoding="utf-8") as source:
                result = json.load(source)
            rows.extend(result["metrics"])
            if writer is None:
                writer = csv.DictWriter(stream, fieldnames=list(result["profiles"][0]))
                writer.writeheader()
            writer.writerows(result["profiles"])
    assert len(rows) == 1750
    write_csv(OUTPUT / "trial-metrics.csv", rows)
    summary, differences = bootstrap_summary(rows)
    write_csv(OUTPUT / "scenario-results.csv", summary)
    write_csv(OUTPUT / "paired-differences.csv", differences)
    metadata = [json.loads(path.read_text()) for path in WORK.glob("fit-*.json")]
    assert len(metadata) == 1750 and all(r["valid"] for r in metadata)
    matched = [r["baseline_max_error"] for r in metadata
               if isinstance(r["baseline_max_error"], (int, float))]
    prefix_errors = []
    for trial in range(7001, 7351):
        original = json.loads((ARCHIVE / f"fit-{trial}.json").read_text())
        fresh_meta, fresh_raw = load_fit(trial, 1)
        k = len(original["H"][0])
        original_raw = np.fromfile(ARCHIVE / f"fit-{trial}.bin", dtype="<f8").reshape(
            (-1, original["ncols"]), order="F")
        length = min(original["keep"], fresh_meta["keep"])
        prefix_errors.append(float(np.max(np.abs(
            fresh_raw[:, :k].reshape(4, fresh_meta["keep"], k)[:, :length] -
            original_raw[:, :k].reshape(4, original["keep"], k)[:, :length]))))
    assert max(prefix_errors) < 1e-12
    checks = {"method": "Fresh complete B-SLIM MCMC fits with explicit half-Cauchy scale in the C++ update",
              "datasets": 350, "patients_per_dataset": 400, "fits": len(metadata), "scales": SCALES,
              "all_coefficient_and_cate_diagnostics_pass": True,
              "max_rhat": max(r["diagnostics"][0] for r in metadata),
              "min_bulk_ess": min(r["diagnostics"][1] for r in metadata),
              "min_tail_ess": min(r["diagnostics"][2] for r in metadata),
              "nuisance_max_rhat": max(r["nuisance_diagnostics"][0] for r in metadata),
              "nuisance_min_bulk_ess": min(r["nuisance_diagnostics"][1] for r in metadata),
              "nuisance_min_tail_ess": min(r["nuisance_diagnostics"][2] for r in metadata),
              "all_nuisance_diagnostics_pass": all(r["nuisance_diagnostics"][0] < 1.01 and
                  min(r["nuisance_diagnostics"][1:]) > 400 for r in metadata),
              "nuisance_rhat_flag_count": sum(r["nuisance_diagnostics"][0] >= 1.01 for r in metadata),
              "retained_per_chain_counts": {n: sum(r["keep"] == n for r in metadata) for n in (1000, 2000, 4000, 8000, 16000)},
              "baseline_draw_matches": len(matched), "maximum_baseline_draw_error": max(matched),
              "baseline_chain_prefix_checks": len(prefix_errors),
              "maximum_baseline_prefix_error": max(prefix_errors)}
    (OUTPUT / "verification.json").write_text(json.dumps(checks, indent=2) + "\n")
    make_figure(summary)
    make_posterior_examples()
    make_report(rows, summary, differences)
    print(json.dumps(checks, indent=2), flush=True)


if __name__ == "__main__":
    main()
