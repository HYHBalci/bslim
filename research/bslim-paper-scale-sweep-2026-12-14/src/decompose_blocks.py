"""Decompose scale sensitivity into main-effect block vs interaction block,
active-signal bias vs null-slope noise, and MCMC mixing sensitivity."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def scale_tag(s: float) -> str:
    return f"{s:g}".replace(".", "p")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--roster", required=True)
    parser.add_argument("--runs-dir", required=True)
    parser.add_argument("--results-dir", required=True)
    parser.add_argument("--scales", default="0.5,1,8")
    args = parser.parse_args()

    roster = pd.read_csv(args.roster)
    runs_dir = Path(args.runs_dir).resolve()
    res_dir = Path(args.results_dir).resolve()
    scales = [float(x) for x in args.scales.split(",")]

    rows = []
    for _, r in roster.iterrows():
        did = str(r["dataset_id"])
        scen = str(r["scenario"])
        for s in scales:
            tag = scale_tag(s)
            mp = runs_dir / f"{did}_scale_{tag}.json"
            bp = runs_dir / f"{did}_scale_{tag}.bin"
            if not (mp.exists() and bp.exists()):
                continue
            meta = json.loads(mp.read_text(encoding="utf-8"))
            raw = np.fromfile(bp, dtype="<f8").reshape(-1, 43)
            coefs = raw[:, :21]  # 0: alpha, 1..6: main, 7..20: int
            sig2_raw = raw[:, 21]
            if not meta.get("sigma2_scale_fixed", False):
                sig2_raw = sig2_raw / (float(meta["outcome_scale"]) ** 2)
            sigma = np.sqrt(sig2_raw)
            tau_glob = raw[:, 22]

            # Split into main (0..5 in 1:7) and interaction (0..13 in 7:21)
            main_c = coefs[:, 1:7]
            int_c = coefs[:, 7:21]
            mq = np.quantile(main_c, [0.025, 0.975], axis=0)
            iq = np.quantile(int_c, [0.025, 0.975], axis=0)
            main_excl = (mq[0] > 0) | (mq[1] < 0)
            int_excl = (iq[0] > 0) | (iq[1] < 0)

            main_mean = main_c.mean(axis=0)
            int_mean = int_c.mean(axis=0)
            main_sd = main_c.std(axis=0, ddof=1)
            int_sd = int_c.std(axis=0, ddof=1)

            # Null masks for main and int
            null_main = np.ones(6, dtype=bool)
            null_int = np.ones(14, dtype=bool)
            if scen == "linear_interaction":
                null_int[6] = False  # pair (2,4) is index 6 in 0..13
            elif scen in ("mild_saturation", "heavy_saturation"):
                null_main[0] = False  # x1 is index 0

            rows.append({
                "dataset_id": did,
                "scenario": scen,
                "scale": s,
                "alpha_mean": float(coefs[:, 0].mean()),
                "alpha_sd": float(coefs[:, 0].std(ddof=1)),
                "sigma_mean": float(sigma.mean()),
                "tau_glob_med": float(np.median(tau_glob)),
                # Null main-effect block (NO global shrinkage in hc-hs)
                "null_main_l2": float(np.sqrt(np.sum(main_mean[null_main] ** 2))),
                "null_main_mean_sd": float(np.mean(main_sd[null_main])),
                "null_main_fp_count": float(np.sum(main_excl[null_main])),
                "null_main_fp_any": float(np.any(main_excl[null_main])),
                # Null interaction block (HAS global shrinkage lambda_glob)
                "null_int_l2": float(np.sqrt(np.sum(int_mean[null_int] ** 2))),
                "null_int_mean_sd": float(np.mean(int_sd[null_int])),
                "null_int_fp_count": float(np.sum(int_excl[null_int])),
                "null_int_fp_any": float(np.any(int_excl[null_int])),
                # Active signals
                "beta1_mean": float(main_mean[0]),
                "beta1_sd": float(main_sd[0]),
                "beta1_excl0": float(main_excl[0]),
                "beta24_mean": float(int_mean[6]),
                "beta24_sd": float(int_sd[6]),
                "beta24_excl0": float(int_excl[6]),
                "max_rhat": float(max(meta["coef_diag"]["max_rhat"], meta["cate_diag"]["max_rhat"])),
                "min_tail_ess": float(min(meta["coef_diag"]["min_tail"], meta["cate_diag"]["min_tail"])),
                "nuis_rhat": float(meta["nuis_diag"]["max_rhat"]),
            })

    bdf = pd.DataFrame(rows)
    bdf.to_csv(res_dir / "block_decomposition_trials.csv", index=False)

    print("=== MAIN-EFFECT vs INTERACTION BLOCK DECOMPOSITION (50 reps/cell) ===")
    grp = bdf.groupby(["scenario", "scale"], sort=False).mean(numeric_only=True).reset_index()
    cols_show = [
        "scenario", "scale", "null_main_l2", "null_main_mean_sd", "null_main_fp_any",
        "null_int_l2", "null_int_mean_sd", "null_int_fp_any",
        "tau_glob_med", "sigma_mean", "beta1_mean", "beta24_mean", "max_rhat", "min_tail_ess"
    ]
    print(grp[cols_show].to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    # Convergence sensitivity split (if trial_metrics.csv exists)
    tm_path = res_dir / "trial_metrics.csv"
    if tm_path.exists():
        tm = pd.read_csv(tm_path)
        print("\n=== CONVERGENCE SENSITIVITY: BEST-MIXING HALF vs WORST-MIXING HALF (by worst max_rhat across scales) ===")
        for scen, g in tm.groupby("scenario", sort=False):
            worst_rhat = g.groupby("dataset_id")[["max_rhat_coef", "max_rhat_cate"]].max().max(axis=1)
            med_r = float(worst_rhat.median())
            for label, ids in [("lower_rhat_half", worst_rhat[worst_rhat <= med_r].index),
                               ("higher_rhat_half", worst_rhat[worst_rhat > med_r].index)]:
                sub = g[g["dataset_id"].isin(ids)]
                ref = sub[sub["scale"] == 1.0].set_index("dataset_id")
                for s in [0.5, 8.0]:
                    cur = sub[sub["scale"] == s].set_index("dataset_id").loc[ref.index]
                    d_rmse = (cur["cate_rmse"] - ref["cate_rmse"]).mean()
                    d_cov = 100 * (cur["cov95"] - ref["cov95"]).mean()
                    d_fdr = 100 * (cur["t25_fdp"] - ref["t25_fdp"]).mean()
                    print(f"  {scen:18s} | {label:16s} (n={len(ids):2d}, med_rhat={med_r:.3f}) | a={s:g} vs 1: dRMSE={d_rmse:+.3f}, dCov={d_cov:+.2f}pp, dT25_FDR={d_fdr:+.2f}pp")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
