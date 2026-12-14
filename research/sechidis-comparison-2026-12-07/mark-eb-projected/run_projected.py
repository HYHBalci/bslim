"""Score the 350 native checkpoints with the projected prior and its matched control."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

import numpy as np

from projected_update import (FIRST, HERE, LAST, MARK_EB, MAX_SD, MIN_SD, NATIVE_WORK,
                              NEW_METHODS, PROTOCOL, ROOT, STARTS, WORK, Projection,
                              SpikeSlab, load_panel, native_grid, score_trial, split_grid, two_methods)
from mixture_update import CONVERGENCE_WINDOW, DRAWS_PER_PROFILE, EVIDENCE_TOLERANCE, KS_TOLERANCE, MAX_ITERATIONS
from native_eb import GRID_STEP, LOG_SD_STEP


def freeze(output):
    verification = json.loads((output / "verification.json").read_bytes())
    if verification["protocol"] != PROTOCOL:
        raise ValueError("Run verify_projected.py for the current projected prior first")
    paths = [HERE / name for name in ("README.md", "projected_update.py", "verify_projected.py", "run_projected.py")]
    paths += [MARK_EB / name for name in ("native_eb.py", "mixture_update.py", "results/protocol.json")]
    paths += [HERE.parent / "proposal.tex", HERE.parent / "native-pilot-overview.tex", output / "verification.json"]
    protocol = {
        "protocol": PROTOCOL, "trial_ids": [FIRST, LAST], "profiles_per_trial": 20,
        "sd_bounds": [MIN_SD, MAX_SD], "starts": STARTS,
        "draws_per_profile": DRAWS_PER_PROFILE, "eb_seed": "5150000 + trial",
        "covariance_shape": "identity with intercept", "design": "participant centering and sample SD",
        "grid_step": GRID_STEP, "log_sd_step": LOG_SD_STEP, "maximum_iterations": MAX_ITERATIONS,
        "convergence_updates": CONVERGENCE_WINDOW, "ks_tolerance": KS_TOLERANCE,
        "log_evidence_tolerance": EVIDENCE_TOLERANCE, "sensitivity_ids": list(range(FIRST, FIRST + 7)),
        "sha256": {path.relative_to(ROOT).as_posix(): sha256(path.read_bytes()).hexdigest() for path in paths},
    }
    saved = output / "protocol.json"
    payload = json.dumps(protocol, indent=2, allow_nan=False) + "\n"
    if saved.is_file() and saved.read_text() != payload:
        raise ValueError("The frozen specification changed. Review the existing protocol and cached outputs.")
    saved.write_text(payload)


def score(task):
    return score_trial(*task)


def sensitivity(task):
    trial, work, native_work = task
    primary = json.loads((work / f"projected-{trial:04}.json").read_bytes())
    d, selected, h, k, _, _, conditionals = load_panel(trial, native_work)
    if (selected + 1).tolist() != primary["profile"]:
        raise ValueError(f"Nominations changed for sensitivity trial {trial}")
    fine, _ = native_grid(h, *conditionals, step=.004, log_sd_step=.0175)
    _, report = split_grid(fine, 400)
    fits, bounds = two_methods(fine, k, trial, draws=256, seed=8480500 + trial)
    truth = np.asarray(primary["truth"])
    notes = []
    for method, multiplier in zip(NEW_METHODS, (k[400:], np.ones(20))):
        row = {"trial": trial, "scenario": d["scenario"], "method": method}
        if method not in primary["intervals"] or method not in bounds:
            notes.append(row | {"error": "Primary or finer-grid fit unavailable"})
            continue
        old_fit = primary["fits"][method]
        chosen = old_fit["starts"][old_fit["winner"]]["trace"][-1]
        params = SpikeSlab(chosen["spike_weight"], chosen["slab_sd"])
        fixed = Projection(report, multiplier).update(params).quantiles([.025, .975])
        old = np.asarray(primary["intervals"][method])
        new = np.asarray(bounds[method])
        covered = (truth >= old[:, 0]) & (truth <= old[:, 1])
        covered_new = (truth >= new[:, 0]) & (truth <= new[:, 1])
        notes.append(row | {"fixed_prior_max_endpoint_shift": float(np.max(np.abs(fixed - old))),
                            "refitted_max_endpoint_shift": float(np.max(np.abs(new - old))),
                            "coverage_changes": int((covered != covered_new).sum()), "finer_fit": fits[method]})
    return notes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("score", "sensitivity"))
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--work", type=Path, default=WORK)
    parser.add_argument("--native-work", type=Path, default=NATIVE_WORK)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
        os.environ[name] = "1"
    work, native_work = args.work.resolve(), args.native_work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    output = HERE / "results"
    ids = list(range(FIRST, LAST + 1)) if args.stage == "score" else list(range(FIRST, FIRST + 7))
    missing = [trial for trial in ids if not (native_work / f"fit-{trial}.json").is_file()]
    if missing:
        sys.exit(f"Native checkpoints missing for {len(missing)} trials, starting at {missing[0]}.")
    tasks = [(trial, work, native_work) for trial in ids]

    if args.stage == "score":
        freeze(output)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for count, trial in enumerate(pool.map(score, tasks), start=1):
                if count % 25 == 0 or count == len(ids):
                    print(f"Scored {count}/{len(ids)} native banks through trial {trial}", flush=True)
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            rows = [row for result in pool.map(sensitivity, tasks) for row in result]
        (output / "sensitivity.json").write_text(json.dumps(rows, allow_nan=False))
        print("Finished finer-grid refits in seven scenarios.")


if __name__ == "__main__":
    main()
