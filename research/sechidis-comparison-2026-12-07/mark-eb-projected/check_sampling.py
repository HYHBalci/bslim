"""Repeat the projected-prior comparison with 256 draws per profile on the same grid."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import os
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "mark-eb"))
from summarize import SCENARIOS, write_rows

from projected_update import FIRST, HERE, LAST, NATIVE_WORK, NEW_METHODS, PROTOCOL, WORK, load_panel, native_grid, two_methods


def repeat(task):
    trial, work, native_work = task
    primary = json.loads((work / f"projected-{trial:04}.json").read_bytes())
    d, selected, h, k, _, _, cond = load_panel(trial, native_work)
    if (primary["protocol"] != PROTOCOL or primary["scenario"] != d["scenario"]
            or primary["profile"] != (selected + 1).tolist()):
        raise ValueError(f"Trial {trial} does not match the primary projection")
    grid, _ = native_grid(h, *cond)
    fits, bounds = two_methods(grid, k, trial, draws=256, seed=8480500 + trial)
    truth = np.asarray(primary["truth"])
    rows = []
    for method in NEW_METHODS:
        old = np.asarray(primary["intervals"][method])
        new = np.asarray(bounds[method])
        miss_old = (truth < old[:, 0]) | (truth > old[:, 1])
        miss_new = (truth < new[:, 0]) | (truth > new[:, 1])
        fit = fits[method]
        chosen = fit["starts"][fit["winner"]]
        params = chosen["trace"][-1]
        rows.append({"trial": trial, "scenario": d["scenario"], "method": method,
                     "primary_fcr": float(miss_old.mean()), "higher_draw_fcr": float(miss_new.mean()),
                     "primary_width": float(np.diff(old, axis=1).mean()), "higher_draw_width": float(np.diff(new, axis=1).mean()),
                     "coverage_changes": int((miss_old != miss_new).sum()), "max_endpoint_shift": float(np.max(np.abs(old - new))),
                     "converged": chosen["converged"], "spike_weight": params["spike_weight"], "slab_sd": params["slab_sd"]})
    return rows


def summarize(rows, output):
    grouped = []
    for scenario in SCENARIOS:
        for method in NEW_METHODS:
            subset = [r for r in rows if r["scenario"] == scenario and r["method"] == method]
            if len(subset) != 50:
                raise ValueError(f"Missing numerical replicates for {scenario} {method}")
            grouped.append({"scenario": scenario, "method": method, "trials": len(subset),
                            "coverage_changes": sum(r["coverage_changes"] for r in subset),
                            "max_endpoint_shift": max(r["max_endpoint_shift"] for r in subset),
                            "iteration_caps": sum(not r["converged"] for r in subset),
                            **{field: float(np.mean([r[field] for r in subset])) for field in
                               ("primary_fcr", "higher_draw_fcr", "primary_width", "higher_draw_width")}})
    write_rows(output / "sampling_refits_by_trial.csv", rows)
    write_rows(output / "sampling_refits_by_scenario.csv", grouped)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=7)
    parser.add_argument("--work", type=Path, default=WORK)
    parser.add_argument("--native-work", type=Path, default=NATIVE_WORK)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
        os.environ[name] = "1"
    output = HERE / "results"
    work = args.work.resolve()
    checkpoint = work / "sampling-refits.csv"
    if checkpoint.is_file():
        with checkpoint.open(newline="", encoding="utf-8") as file:
            rows = [{**r, "trial": int(r["trial"]), "converged": r["converged"] == "True",
                     "coverage_changes": int(r["coverage_changes"]), **{field: float(r[field]) for field in
                     ("primary_fcr", "higher_draw_fcr", "primary_width", "higher_draw_width",
                      "max_endpoint_shift", "spike_weight", "slab_sd")}} for r in csv.DictReader(file)]
    else:
        tasks = ((i, work, args.native_work.resolve()) for i in range(FIRST, LAST + 1))
        rows = []
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for count, item in enumerate(pool.map(repeat, tasks), start=1):
                rows.extend(item)
                if count % 50 == 0:
                    print(f"Repeated posterior sampling in {count}/350 trials", flush=True)
        staging = checkpoint.with_suffix(".tmp")
        write_rows(staging, rows)
        staging.replace(checkpoint)
    summarize(rows, output)


if __name__ == "__main__":
    main()
