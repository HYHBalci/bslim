"""Score completed B-SLIM paper-scenario scale sweep checkpoints.

Reads compact 43-column float64 binary draw files + immutable cohort CSVs,
reconstructs exact n x n_draws CATE posteriors via H @ theta.T, and computes:
  1. Posterior sensitivity vs scale 1 (CATE mean, SD, endpoints, width, tau-ATE, sigma)
  2. Interval calibration (all-patient 95/80/90/50 coverage, width, CRPS, Winkler;
     declared-set coverage & FCR; frozen scale-1 selection coverage & width)
  3. Patient discoveries at top 25% (primary), 10%, 50% empirical true-CATE cutoffs:
     unconditional FDR = E[V / max(R, 1)], conditional FDR = E[V / R | R > 0],
     sensitivity, mean selected count R, empty-selection rate P(R = 0),
     and homogeneous 20-null-modifier false-positive rates
  4. Whole-trial paired bootstrap 95% CIs (10,000 resamples within cell)
  5. Convergence & nuisance-scale diagnostic summary
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def scale_tag(s: float) -> str:
    return f"{s:g}".replace(".", "p")


def build_H(X: np.ndarray) -> np.ndarray:
    """Match bslim continuous_or_binary 14-pair interaction design."""
    n, p = X.shape
    assert p == 6
    is_cb = [True, True, True, True, False, False]
    cols = [np.ones((n, 1), dtype=np.float64), X]
    for j in range(p - 1):
        for k in range(j + 1, p):
            if is_cb[j] or is_cb[k]:
                cols.append((X[:, j] * X[:, k])[:, None])
    H = np.hstack(cols)
    assert H.shape == (n, 21)
    return H


def empirical_crps(tau_sorted: np.ndarray, truth: np.ndarray) -> float:
    """Exact empirical CRPS over all retained draws (n x m sorted matrix)."""
    m = tau_sorted.shape[1]
    w = (2.0 * np.arange(1, m + 1, dtype=np.float64) - m - 1.0) / (m * m)
    term1 = np.mean(np.abs(tau_sorted - truth[:, None]), axis=1)
    term2 = tau_sorted @ w
    return float(np.mean(term1 - term2))


def winkler_score(lo: np.ndarray, hi: np.ndarray, truth: np.ndarray, alpha: float = 0.05) -> float:
    return float(
        np.mean((hi - lo) + (2.0 / alpha) * np.maximum(0.0, lo - truth) + (2.0 / alpha) * np.maximum(0.0, truth - hi))
    )


def score_tier(
    truth: np.ndarray,
    lo: np.ndarray,
    hi: np.ndarray,
    tau_draws: np.ndarray,
    top_pct: int,
    is_homogeneous: bool,
) -> dict[str, float]:
    q = 1.0 - top_pct / 100.0
    delta = float(np.quantile(truth, q))
    # Strict above-threshold rule (README Section 3):
    # In Homogeneous (tau == 3), strict > gives 0 true responders so all declarations are false.
    true_pos = truth > delta
    selected = lo > delta
    R = int(np.sum(selected))
    V = int(np.sum(selected & (~true_pos)))
    TP = int(np.sum(selected & true_pos))
    n_true = int(np.sum(true_pos))
    fdp = V / max(R, 1)
    cond_fdp = (V / R) if R > 0 else np.nan
    sens = (TP / n_true) if n_true > 0 else np.nan

    # Non-strict >= cross-check (paper metrics.R convention) for heterogeneous scenarios
    if not is_homogeneous:
        tp_ge = truth >= delta
        sel_ge = lo >= delta
        R_ge = int(np.sum(sel_ge))
        V_ge = int(np.sum(sel_ge & (~tp_ge)))
        TP_ge = int(np.sum(sel_ge & tp_ge))
        prec_ge = (TP_ge / R_ge) if R_ge > 0 else np.nan
        sens_ge = TP_ge / int(np.sum(tp_ge))
    else:
        prec_ge = np.nan
        sens_ge = np.nan

    # Coverage / FCR among declared patients
    covered = (truth >= lo) & (truth <= hi)
    if R > 0:
        decl_cov = float(np.mean(covered[selected]))
        decl_fcr = 1.0 - decl_cov
        decl_width = float(np.mean((hi - lo)[selected]))
    else:
        decl_cov = np.nan
        decl_fcr = 0.0  # FCR convention: 0 false-coverage proportion when R = 0
        decl_width = np.nan

    p_gt_delta = float(np.mean(tau_draws > delta))
    tag = f"t{top_pct}"
    return {
        f"{tag}_delta": delta,
        f"{tag}_R": float(R),
        f"{tag}_prop_sel": R / len(truth),
        f"{tag}_V": float(V),
        f"{tag}_TP": float(TP),
        f"{tag}_empty": float(R == 0),
        f"{tag}_fdp": fdp,
        f"{tag}_cond_fdp": cond_fdp,
        f"{tag}_sens": sens,
        f"{tag}_prec_ge": prec_ge,
        f"{tag}_sens_ge": sens_ge,
        f"{tag}_decl_cov": decl_cov,
        f"{tag}_decl_fcr": decl_fcr,
        f"{tag}_decl_width": decl_width,
        f"{tag}_p_gt_delta": p_gt_delta,
    }


def paired_bootstrap_ci(
    diffs: np.ndarray, n_boot: int = 10000, rng: np.random.Generator | None = None
) -> tuple[float, float, float, float]:
    x = diffs[np.isfinite(diffs)]
    k = len(x)
    if k == 0:
        return np.nan, np.nan, np.nan, np.nan
    mean = float(np.mean(x))
    mcse = float(np.std(x, ddof=1) / np.sqrt(k)) if k > 1 else np.nan
    if k < 2:
        return mean, mcse, np.nan, np.nan
    if rng is None:
        rng = np.random.default_rng(20261214)
    idx = rng.integers(0, k, size=(n_boot, k))
    boot_means = np.mean(x[idx], axis=1)
    lo, hi = np.quantile(boot_means, [0.025, 0.975])
    return mean, mcse, float(lo), float(hi)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--roster", required=True)
    parser.add_argument("--runs-dir", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--scales", default="0.5,1,8")
    parser.add_argument("--ref-scale", type=float, default=1.0)
    args = parser.parse_args()

    repo_root = Path.cwd().resolve()
    study_dir = repo_root / "research" / "bslim-paper-scale-sweep-2026-12-14"
    cohorts_dir = study_dir / "data" / "cohorts"
    runs_dir = Path(args.runs_dir).resolve()
    out_dir = Path(args.out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    roster = pd.read_csv(args.roster)
    scales = [float(x) for x in args.scales.split(",") if x.strip()]
    ref_scale = float(args.ref_scale)
    assert ref_scale in scales, f"ref-scale {ref_scale} must be in {scales}"

    trial_rows: list[dict] = []
    # Cache per-dataset scale-1 arrays for paired movement & frozen-selection comparisons
    paired_cache: dict[str, dict[float, dict]] = {}

    for _, r in roster.iterrows():
        did = str(r["dataset_id"])
        cohort_csv = cohorts_dir / f"{did}.csv"
        if not cohort_csv.exists():
            continue
        # Only score datasets where ALL requested scales are present
        present = all(
            (runs_dir / f"{did}_scale_{scale_tag(s)}.json").exists()
            and (runs_dir / f"{did}_scale_{scale_tag(s)}.bin").exists()
            for s in scales
        )
        if not present:
            continue

        coh = pd.read_csv(cohort_csv)
        X = coh[["x1", "x2", "x3", "x4", "x5_1", "x5_2"]].to_numpy(dtype=np.float64)
        truth = coh["tau"].to_numpy(dtype=np.float64)
        true_ate = float(np.mean(truth))
        H = build_H(X)
        is_hom = str(r["scenario"]) == "homogeneous"
        n = len(truth)

        per_scale: dict[float, dict] = {}
        for s in scales:
            tag = scale_tag(s)
            meta = json.loads((runs_dir / f"{did}_scale_{tag}.json").read_text(encoding="utf-8"))
            raw = np.fromfile(runs_dir / f"{did}_scale_{tag}.bin", dtype="<f8").reshape(-1, 43)
            coefs = raw[:, :21]  # (M, 21) in original outcome units
            sig2_raw = raw[:, 21]
            if not meta.get("sigma2_scale_fixed", False):
                sig2_raw = sig2_raw / (float(meta["outcome_scale"]) ** 2)
            sigma = np.sqrt(sig2_raw)  # residual SD in original outcome units
            tau_glob = raw[:, 22]

            # Exact n x M CATE posterior matrix
            tau = H @ coefs.T
            tau_sorted = np.sort(tau, axis=1)
            m = tau_sorted.shape[1]

            def row_q(p: float) -> np.ndarray:
                h = (m - 1) * p
                lo_i = int(np.floor(h))
                hi_i = int(np.ceil(h))
                g = h - lo_i
                if g == 0:
                    return tau_sorted[:, lo_i]
                return tau_sorted[:, lo_i] + g * (tau_sorted[:, hi_i] - tau_sorted[:, lo_i])

            tau_mean = np.mean(tau, axis=1)
            tau_sd = np.std(tau, axis=1, ddof=1)
            lo95, hi95 = row_q(0.025), row_q(0.975)
            lo90, hi90 = row_q(0.05), row_q(0.95)
            lo80, hi80 = row_q(0.10), row_q(0.90)
            lo50, hi50 = row_q(0.25), row_q(0.75)

            # CATE - ATE (within each draw)
            ate_draws = np.mean(tau, axis=0)
            delta_draws = tau - ate_draws[None, :]
            delta_sd = np.std(delta_draws, axis=1, ddof=1)
            delta_lo = np.quantile(delta_draws, 0.025, axis=1)
            delta_hi = np.quantile(delta_draws, 0.975, axis=1)

            # ATE summary
            ate_mean = float(np.mean(ate_draws))
            ate_lo, ate_hi = np.quantile(ate_draws, [0.025, 0.975])

            # Coefficient exclusions (20 non-intercept slopes: indices 1..20)
            coef_q = np.quantile(coefs[:, 1:21], [0.025, 0.975], axis=0)
            mod_excl0 = (coef_q[0] > 0.0) | (coef_q[1] < 0.0)
            main_excl0 = mod_excl0[:6]
            int_excl0 = mod_excl0[6:]
            # True null mask among the 20 non-intercept slopes:
            # - homogeneous: all 20 null
            # - linear_interaction: x2*x4 (col 13 -> index 12 in 0..19) is active; 19 null
            # - mild/heavy_saturation: x1 (index 0 in 0..19) is active; 19 null
            null_mask = np.ones(20, dtype=bool)
            if str(r["scenario"]) == "linear_interaction":
                null_mask[12] = False
            elif str(r["scenario"]) in ("mild_saturation", "heavy_saturation"):
                null_mask[0] = False
            null_excl0 = mod_excl0[null_mask]

            covered95 = (truth >= lo95) & (truth <= hi95)
            width95 = hi95 - lo95

            row_dict = {
                "dataset_id": did,
                "cell_id": int(r["cell_id"]),
                "scenario": str(r["scenario"]),
                "mu_form": str(r["mu_form"]),
                "replicate": int(r["replicate"]),
                "n": n,
                "scale": s,
                "draws_per_chain": int(meta["draws_per_chain"]),
                "valid": bool(meta["valid"]),
                "max_rhat_coef": float(meta["coef_diag"]["max_rhat"]),
                "max_rhat_cate": float(meta["cate_diag"]["max_rhat"]),
                "min_ess_bulk": float(min(meta["coef_diag"]["min_bulk"], meta["cate_diag"]["min_bulk"])),
                "min_ess_tail": float(min(meta["coef_diag"]["min_tail"], meta["cate_diag"]["min_tail"])),
                "max_rhat_nuis": float(meta["nuis_diag"]["max_rhat"]),
                "elapsed_seconds": float(meta["elapsed_seconds"]),
                # Point & ATE
                "ate_err": ate_mean - true_ate,
                "ate_sq_err": (ate_mean - true_ate) ** 2,
                "ate_cov95": float(ate_lo <= true_ate <= ate_hi),
                "ate_width95": float(ate_hi - ate_lo),
                "cate_rmse": float(np.sqrt(np.mean((tau_mean - truth) ** 2))),
                "cate_bias": float(np.mean(tau_mean - truth)),
                "cate_sd_mean": float(np.mean(tau_sd)),
                "delta_sd_mean": float(np.mean(delta_sd)),
                "delta_width95_mean": float(np.mean(delta_hi - delta_lo)),
                "sigma_mean": float(np.mean(sigma)),
                "tau_glob_median": float(np.median(tau_glob)),
                # All-patient intervals
                "cov95": float(np.mean(covered95)),
                "width95": float(np.mean(width95)),
                "cov90": float(np.mean((truth >= lo90) & (truth <= hi90))),
                "cov80": float(np.mean((truth >= lo80) & (truth <= hi80))),
                "cov50": float(np.mean((truth >= lo50) & (truth <= hi50))),
                "winkler95": winkler_score(lo95, hi95, truth, 0.05),
                "crps": empirical_crps(tau_sorted, truth),
                # Coefficient exclusions (all 20 slopes + strictly null slopes)
                "mod_excl0_count": float(np.sum(mod_excl0)),
                "mod_excl0_any": float(np.any(mod_excl0)),
                "null_mod_fp_count": float(np.sum(null_excl0)),
                "null_mod_fp_any": float(np.any(null_excl0)),
                "main_excl0_count": float(np.sum(main_excl0)),
                "int_excl0_count": float(np.sum(int_excl0)),
                # Beta_{2,4} (x2*x4 is pair (2,4) -> index in 14 pairs: (1,2),(1,3),(1,4),(1,5),(1,6),(2,3),(2,4) = 7th interaction = col 1+6+6=13)
                "beta_24_mean": float(np.mean(coefs[:, 13])),
                "beta_24_excl0": float(mod_excl0[12]),
            }

            for top_pct in (10, 25, 50):
                row_dict.update(score_tier(truth, lo95, hi95, tau, top_pct, is_hom))

            per_scale[s] = {
                "row": row_dict,
                "tau_mean": tau_mean,
                "tau_sd": tau_sd,
                "lo95": lo95,
                "hi95": hi95,
                "width95": width95,
                "covered95": covered95,
                "delta_q25": float(np.quantile(truth, 0.75)),
                "p_gt_q25": np.mean(tau > float(np.quantile(truth, 0.75)), axis=1),
                "sel_q25": lo95 > float(np.quantile(truth, 0.75)),
                "sel_q10": lo95 > float(np.quantile(truth, 0.90)),
                "sel_q50": lo95 > float(np.quantile(truth, 0.50)),
            }

        # Attach paired posterior movement & frozen scale-1 selection metrics
        ref = per_scale[ref_scale]
        for s in scales:
            cur = per_scale[s]
            rd = cur["row"]
            rd["abs_mean_shift"] = float(np.mean(np.abs(cur["tau_mean"] - ref["tau_mean"])))
            rd["rel_mean_shift_sd"] = float(np.mean(np.abs(cur["tau_mean"] - ref["tau_mean"]) / ref["tau_sd"]))
            rd["abs_endpoint_shift"] = float(
                0.5 * (np.mean(np.abs(cur["lo95"] - ref["lo95"])) + np.mean(np.abs(cur["hi95"] - ref["hi95"])))
            )
            rd["width_ratio_vs_ref"] = float(np.mean(cur["width95"]) / np.mean(ref["width95"]))
            rd["abs_p_q25_shift"] = float(np.mean(np.abs(cur["p_gt_q25"] - ref["p_gt_q25"])))
            rd["q25_decl_disagree"] = float(np.mean(cur["sel_q25"] != ref["sel_q25"]))

            # Frozen scale-1 top-25% responder selection coverage & width
            for tag, mask in (("t25", ref["sel_q25"]), ("t10", ref["sel_q10"]), ("t50", ref["sel_q50"])):
                if np.any(mask):
                    rd[f"{tag}_frozen_cov"] = float(np.mean(cur["covered95"][mask]))
                    rd[f"{tag}_frozen_width"] = float(np.mean(cur["width95"][mask]))
                else:
                    rd[f"{tag}_frozen_cov"] = np.nan
                    rd[f"{tag}_frozen_width"] = np.nan
            trial_rows.append(rd)

    df = pd.DataFrame(trial_rows)
    if df.empty:
        print("No complete paired datasets found to score.")
        return 1

    df.to_csv(out_dir / "trial_metrics.csv", index=False)

    # Cell x scale summary table
    summary_cols = [
        "cate_rmse", "ate_cov95", "cov95", "width95", "crps", "winkler95",
        "delta_width95_mean", "sigma_mean", "tau_glob_median",
        "abs_mean_shift", "rel_mean_shift_sd", "abs_endpoint_shift", "width_ratio_vs_ref",
        "q25_decl_disagree", "mod_excl0_count", "mod_excl0_any", "null_mod_fp_count", "null_mod_fp_any", "beta_24_mean", "beta_24_excl0",
        "t25_fdp", "t25_cond_fdp", "t25_sens", "t25_R", "t25_empty", "t25_decl_cov", "t25_decl_fcr", "t25_frozen_cov", "t25_frozen_width",
        "t10_fdp", "t10_cond_fdp", "t10_sens", "t10_R", "t10_empty", "t10_decl_cov", "t10_frozen_cov",
        "t50_fdp", "t50_cond_fdp", "t50_sens", "t50_R", "t50_empty", "t50_decl_cov", "t50_frozen_cov",
        "max_rhat_coef", "max_rhat_cate", "max_rhat_nuis", "valid", "draws_per_chain", "elapsed_seconds",
    ]
    agg_rows = []
    for (scen, mu), g_cell in df.groupby(["scenario", "mu_form"], sort=False):
        for s, g in g_cell.groupby("scale"):
            rec = {"scenario": scen, "mu_form": mu, "scale": s, "n_trials": len(g)}
            for col in summary_cols:
                vals = g[col].to_numpy(dtype=np.float64)
                fin = vals[np.isfinite(vals)]
                rec[col] = float(np.mean(fin)) if len(fin) else np.nan
                rec[f"{col}_mcse"] = float(np.std(fin, ddof=1) / np.sqrt(len(fin))) if len(fin) > 1 else np.nan
                if col in ("t25_cond_fdp", "t10_cond_fdp", "t50_cond_fdp", "t25_decl_cov", "t25_frozen_cov"):
                    rec[f"{col}_n_nonempty"] = int(len(fin))
            agg_rows.append(rec)
    summary_df = pd.DataFrame(agg_rows)
    summary_df.to_csv(out_dir / "scenario_summary.csv", index=False)

    # Whole-trial paired differences vs ref_scale (with 10,000-resample bootstrap 95% CI)
    rng = np.random.default_rng(20261214)
    paired_metrics = [
        "cate_rmse", "cov95", "width95", "crps", "delta_width95_mean", "mod_excl0_count", "mod_excl0_any", "null_mod_fp_count", "null_mod_fp_any",
        "t25_fdp", "t25_cond_fdp", "t25_sens", "t25_R", "t25_empty", "t25_decl_fcr", "t25_frozen_cov", "t25_frozen_width",
        "t10_fdp", "t10_cond_fdp", "t10_sens", "t10_R", "t10_empty",
        "t50_fdp", "t50_cond_fdp", "t50_sens", "t50_R", "t50_empty",
    ]
    pair_rows = []
    for (scen, mu), g_cell in df.groupby(["scenario", "mu_form"], sort=False):
        ref_df = g_cell[g_cell["scale"] == ref_scale].set_index("dataset_id")
        for s in scales:
            if s == ref_scale:
                continue
            cur_df = g_cell[g_cell["scale"] == s].set_index("dataset_id").loc[ref_df.index]
            for mcol in paired_metrics:
                diffs = cur_df[mcol].to_numpy(dtype=np.float64) - ref_df[mcol].to_numpy(dtype=np.float64)
                mean, mcse, ci_lo, ci_hi = paired_bootstrap_ci(diffs, n_boot=10000, rng=rng)
                pair_rows.append(
                    {
                        "scenario": scen,
                        "mu_form": mu,
                        "scale": s,
                        "ref_scale": ref_scale,
                        "metric": mcol,
                        "n_paired_finite": int(np.sum(np.isfinite(diffs))),
                        "diff_mean": mean,
                        "diff_mcse": mcse,
                        "boot_lo95": ci_lo,
                        "boot_hi95": ci_hi,
                    }
                )
    paired_df = pd.DataFrame(pair_rows)
    paired_df.to_csv(out_dir / "paired_differences.csv", index=False)

    # Compact human-readable Markdown report
    lines = [
        "# B-SLIM Concentrated Paper-Scenario Scale Sweep Results",
        "",
        f"Scored **{df['dataset_id'].nunique()}** paired datasets ({len(df)} fits) across scales `{scales}`.",
        "",
        "## 1. Posterior Movement, Calibration & Null-Modifier False Positives",
        "",
        "| Scenario | Scale | Trials | CATE RMSE | 95% Cov | Width | CRPS | |Δmean|/SD | Null-Mod FP | Any Null FP | Max Rhat |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in summary_df.iterrows():
        lines.append(
            f"| {r['scenario']} | {r['scale']:g} | {int(r['n_trials'])} | {r['cate_rmse']:.3f} | "
            f"{100*r['cov95']:.1f}% | {r['width95']:.3f} | {r['crps']:.3f} | "
            f"{r['rel_mean_shift_sd']:.3f} | {r['null_mod_fp_count']:.2f} | {100*r['null_mod_fp_any']:.1f}% | "
            f"{max(r['max_rhat_coef'], r['max_rhat_cate']):.3f} |"
        )

    lines += [
        "",
        "## 2. Patient Discoveries — Top 25% Tier (Primary)",
        "",
        "| Scenario | Scale | Uncond FDR | Cond FDR (R>0) | Sens | Mean R | Empty (R=0) | Decl FCR | Frozen-a1 Cov | Frozen-a1 Width |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in summary_df.iterrows():
        cfdr = f"{100*r['t25_cond_fdp']:.1f}%" if np.isfinite(r["t25_cond_fdp"]) else "—"
        sens = f"{100*r['t25_sens']:.1f}%" if np.isfinite(r["t25_sens"]) else "—"
        fcov = f"{100*r['t25_frozen_cov']:.1f}%" if np.isfinite(r["t25_frozen_cov"]) else "—"
        fwid = f"{r['t25_frozen_width']:.3f}" if np.isfinite(r["t25_frozen_width"]) else "—"
        lines.append(
            f"| {r['scenario']} | {r['scale']:g} | {100*r['t25_fdp']:.1f}% ({100*r['t25_fdp_mcse']:.1f}) | "
            f"{cfdr} | {sens} | {r['t25_R']:.1f} | {100*r['t25_empty']:.1f}% | "
            f"{100*r['t25_decl_fcr']:.1f}% | {fcov} | {fwid} |"
        )

    lines += [
        "",
        "## 3. Patient Discoveries — Top 10% and Top 50% Tiers",
        "",
        "| Scenario | Scale | T10 FDR | T10 CondFDR | T10 Sens | T10 R | T50 FDR | T50 CondFDR | T50 Sens | T50 R |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in summary_df.iterrows():
        t10c = f"{100*r['t10_cond_fdp']:.1f}%" if np.isfinite(r["t10_cond_fdp"]) else "—"
        t10s = f"{100*r['t10_sens']:.1f}%" if np.isfinite(r["t10_sens"]) else "—"
        t50c = f"{100*r['t50_cond_fdp']:.1f}%" if np.isfinite(r["t50_cond_fdp"]) else "—"
        t50s = f"{100*r['t50_sens']:.1f}%" if np.isfinite(r["t50_sens"]) else "—"
        lines.append(
            f"| {r['scenario']} | {r['scale']:g} | {100*r['t10_fdp']:.1f}% | {t10c} | {t10s} | {r['t10_R']:.1f} | "
            f"{100*r['t50_fdp']:.1f}% | {t50c} | {t50s} | {r['t50_R']:.1f} |"
        )

    lines += [
        "",
        "## 4. Key Paired Differences vs Scale 1 (95% Whole-Trial Bootstrap CI)",
        "",
        "| Scenario | Scale | Δ T25 FDR (pp) | Δ T25 Sens (pp) | Δ T10 FDR (pp) | Δ 95% Cov (pp) | Δ Width | Δ CATE RMSE |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for (scen, mu), _ in summary_df.groupby(["scenario", "mu_form"], sort=False):
        for s in scales:
            if s == ref_scale:
                continue
            sub = paired_df[(paired_df["scenario"] == scen) & (paired_df["mu_form"] == mu) & (paired_df["scale"] == s)].set_index("metric")

            def fmt_pp(m: str) -> str:
                if m not in sub.index or not np.isfinite(sub.loc[m, "diff_mean"]):
                    return "—"
                row = sub.loc[m]
                return f"{100*row['diff_mean']:+.2f} [{100*row['boot_lo95']:+.2f}, {100*row['boot_hi95']:+.2f}]"

            def fmt_val(m: str) -> str:
                if m not in sub.index or not np.isfinite(sub.loc[m, "diff_mean"]):
                    return "—"
                row = sub.loc[m]
                return f"{row['diff_mean']:+.3f} [{row['boot_lo95']:+.3f}, {row['boot_hi95']:+.3f}]"

            lines.append(
                f"| {scen} | {s:g} | {fmt_pp('t25_fdp')} | {fmt_pp('t25_sens')} | {fmt_pp('t10_fdp')} | "
                f"{fmt_pp('cov95')} | {fmt_val('width95')} | {fmt_val('cate_rmse')} |"
            )

    (out_dir / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
