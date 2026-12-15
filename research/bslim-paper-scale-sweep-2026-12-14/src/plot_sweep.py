"""Generate diagnostic and publication figures for the B-SLIM paper-scenario scale sweep."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


SCENARIO_LABELS = {
    "homogeneous": "Homogeneous (τ = 3)",
    "linear_interaction": "Linear interaction (1 + 2x₂x₄)",
    "mild_saturation": "Mild saturation (sigmoid 0.4)",
    "heavy_saturation": "Heavy saturation (sigmoid 2.5)",
}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--results-dir", required=True)
    parser.add_argument("--out-dir", required=True)
    args = parser.parse_args()

    res_dir = Path(args.results_dir).resolve()
    out_dir = Path(args.out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    summary = pd.read_csv(res_dir / "scenario_summary.csv")
    paired = pd.read_csv(res_dir / "paired_differences.csv")

    scenarios = list(dict.fromkeys(summary["scenario"]))
    n_scen = len(scenarios)
    scales = sorted(summary["scale"].unique())
    x_pos = np.arange(len(scales))

    # Figure 1: 4-row x n_scen-col dashboard (Top-25% FDR, Top-25% Sens, 95% Cov & Width, CATE RMSE & Null-Mod FP)
    fig, axes = plt.subplots(4, n_scen, figsize=(4.2 * n_scen, 11.5), sharex=True)
    if n_scen == 1:
        axes = axes[:, None]

    for col, scen in enumerate(scenarios):
        sub = summary[summary["scenario"] == scen].sort_values("scale")
        title = SCENARIO_LABELS.get(scen, scen)
        n_tr = int(sub["n_trials"].iloc[0])

        # Row 0: Top-25% and Top-10% unconditional FDR
        ax = axes[0, col]
        ax.errorbar(x_pos - 0.05, 100 * sub["t25_fdp"], yerr=100 * sub["t25_fdp_mcse"],
                    marker="o", lw=2, capsize=3, label="Top 25% FDR", color="#1f77b4")
        ax.errorbar(x_pos + 0.05, 100 * sub["t10_fdp"], yerr=100 * sub["t10_fdp_mcse"],
                    marker="s", lw=1.6, ls="--", capsize=3, label="Top 10% FDR", color="#d62728")
        ax.set_title(f"{title}\n(n_trials = {n_tr})", fontsize=10.5, fontweight="bold")
        if col == 0:
            ax.set_ylabel("Unconditional FDR (%)")
            ax.legend(fontsize=8, frameon=False)
        ax.grid(alpha=0.25)

        # Row 1: Top-25% sensitivity (or mean false R for Homogeneous)
        ax = axes[1, col]
        if scen == "homogeneous":
            ax.errorbar(x_pos, sub["t25_R"], yerr=sub["t25_R_mcse"],
                        marker="o", lw=2, capsize=3, color="#9467bd", label="Mean false R")
            ax.set_ylabel("Mean false declarations R" if col == 0 else "")
            ax.legend(fontsize=8, frameon=False)
        else:
            ax.errorbar(x_pos - 0.05, 100 * sub["t25_sens"], yerr=100 * sub["t25_sens_mcse"],
                        marker="o", lw=2, capsize=3, color="#2ca02c", label="Top 25% Sens")
            ax.errorbar(x_pos + 0.05, 100 * sub["t10_sens"], yerr=100 * sub["t10_sens_mcse"],
                        marker="s", lw=1.6, ls="--", capsize=3, color="#ff7f0e", label="Top 10% Sens")
            if col == 0:
                ax.set_ylabel("Sensitivity (%)")
            ax.legend(fontsize=8, frameon=False)
        ax.grid(alpha=0.25)

        # Row 2: All-patient 95% coverage & CI width (dual axis)
        ax = axes[2, col]
        l1 = ax.errorbar(x_pos, 100 * sub["cov95"], yerr=100 * sub["cov95_mcse"],
                         marker="o", lw=2, capsize=3, color="#1f77b4", label="95% Coverage")
        ax.axhline(95.0, color="gray", ls=":", lw=1)
        ax2 = ax.twinx()
        l2 = ax2.errorbar(x_pos + 0.08, sub["width95"], yerr=sub["width95_mcse"],
                          marker="^", lw=1.6, ls="--", capsize=3, color="#e377c2", label="95% Width")
        if col == 0:
            ax.set_ylabel("95% Coverage (%)", color="#1f77b4")
        if col == n_scen - 1:
            ax2.set_ylabel("Mean 95% CI Width", color="#e377c2")
        ax.grid(alpha=0.25)

        # Row 3: CATE RMSE & Null-modifier FP count
        ax = axes[3, col]
        ax.errorbar(x_pos, sub["cate_rmse"], yerr=sub["cate_rmse_mcse"],
                    marker="o", lw=2, capsize=3, color="#333333", label="CATE RMSE")
        ax2 = ax.twinx()
        ax2.errorbar(x_pos + 0.08, sub["null_mod_fp_count"], yerr=sub["null_mod_fp_count_mcse"],
                     marker="D", lw=1.5, ls="--", capsize=3, color="#d62728", label="Null-Mod FPs")
        ax.set_xticks(x_pos)
        ax.set_xticklabels([f"a = {s:g}" for s in scales])
        ax.set_xlabel("Half-Cauchy local scale")
        if col == 0:
            ax.set_ylabel("CATE RMSE", color="#333333")
        if col == n_scen - 1:
            ax2.set_ylabel("Mean Null-Slope FPs", color="#d62728")
        ax.grid(alpha=0.25)

    fig.suptitle("B-SLIM Paper-Scenario Prior-Scale Sensitivity (n = 500, nonlinear μ)", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(out_dir / "scale_sensitivity_dashboard.png", dpi=180)
    fig.savefig(out_dir / "scale_sensitivity_dashboard.pdf")
    plt.close(fig)

    # Figure 2: Paired differences vs scale 1 (95% whole-trial bootstrap CIs)
    metrics_spec = [
        ("t25_fdp", "Δ Top-25% FDR (pp)", 100.0),
        ("t10_fdp", "Δ Top-10% FDR (pp)", 100.0),
        ("t25_sens", "Δ Top-25% Sens (pp)", 100.0),
        ("cov95", "Δ 95% Coverage (pp)", 100.0),
        ("width95", "Δ 95% CI Width", 1.0),
        ("cate_rmse", "Δ CATE RMSE", 1.0),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(13, 7.2))
    axes_flat = axes.ravel()
    comp_scales = sorted(paired["scale"].unique())
    colors = {0.5: "#1f77b4", 2.0: "#2ca02c", 4.0: "#ff7f0e", 8.0: "#d62728"}

    for ax, (mcol, ylabel, mult) in zip(axes_flat, metrics_spec):
        ax.axhline(0.0, color="black", lw=1, ls=":")
        for si, sc in enumerate(comp_scales):
            offset = (si - (len(comp_scales) - 1) / 2.0) * 0.22
            xs, ys, lo_err, hi_err = [], [], [], []
            for idx, scen in enumerate(scenarios):
                row = paired[(paired["scenario"] == scen) & (paired["scale"] == sc) & (paired["metric"] == mcol)]
                if row.empty or not np.isfinite(row["diff_mean"].iloc[0]):
                    continue
                val = mult * row["diff_mean"].iloc[0]
                lo = mult * row["boot_lo95"].iloc[0]
                hi = mult * row["boot_hi95"].iloc[0]
                xs.append(idx + offset)
                ys.append(val)
                lo_err.append(max(0.0, val - lo))
                hi_err.append(max(0.0, hi - val))
            if xs:
                ax.errorbar(xs, ys, yerr=[lo_err, hi_err], fmt="o", capsize=4, lw=1.8,
                            color=colors.get(sc, "gray"), label=f"a = {sc:g} vs 1")
        ax.set_xticks(range(n_scen))
        ax.set_xticklabels([s.replace("_", "\n") for s in scenarios], fontsize=9)
        ax.set_ylabel(ylabel)
        ax.grid(alpha=0.25)
    axes_flat[0].legend(fontsize=8.5, frameon=False)
    fig.suptitle("Paired Differences vs Reference Scale a = 1 (95% Whole-Trial Bootstrap CIs)", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(out_dir / "paired_differences.png", dpi=180)
    fig.savefig(out_dir / "paired_differences.pdf")
    plt.close(fig)

    print(f"Saved figures to {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
