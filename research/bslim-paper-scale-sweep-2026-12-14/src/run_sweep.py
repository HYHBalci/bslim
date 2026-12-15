"""Parallel orchestrator for the B-SLIM paper-scenario half-Cauchy scale sweep.

Dispatches independent (dataset_id, scale) jobs across local worker processes,
limits BLAS/OpenMP threads to 1 per worker to avoid oversubscription, resumes
cleanly from verified checkpoints, and prints live progress + ETA.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import json
import os
import subprocess
import sys
import time
from pathlib import Path


def scale_tag(s: float) -> str:
    return f"{s:g}".replace(".", "p")


def is_complete(out_dir: Path, dataset_id: str, scale: float, max_draws: int) -> bool:
    tag = scale_tag(scale)
    meta_path = out_dir / f"{dataset_id}_scale_{tag}.json"
    bin_path = out_dir / f"{dataset_id}_scale_{tag}.bin"
    if not (meta_path.exists() and bin_path.exists()):
        return False
    try:
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        return bool(meta.get("valid")) or int(meta.get("draws_per_chain", 0)) >= max_draws
    except Exception:
        return False


def run_job(
    rscript: str,
    worker_script: Path,
    roster_csv: Path,
    dataset_id: str,
    scale: float,
    burnin: int,
    init_draws: int,
    max_draws: int,
    out_dir: Path,
    repo_root: Path,
) -> tuple[str, float, int, float, str]:
    t0 = time.monotonic()
    env = os.environ.copy()
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env[var] = "1"
    cmd = [
        rscript,
        "--vanilla",
        str(worker_script),
        str(roster_csv),
        dataset_id,
        f"{scale:g}",
        str(burnin),
        str(init_draws),
        str(max_draws),
        str(out_dir),
    ]
    proc = subprocess.run(
        cmd,
        cwd=str(repo_root),
        env=env,
        capture_output=True,
        text=True,
    )
    elapsed = time.monotonic() - t0
    msg = (proc.stdout.strip().splitlines()[-1] if proc.stdout.strip() else "")
    if proc.returncode != 0:
        msg = f"ERROR rc={proc.returncode}: {proc.stderr.strip()[-400:]}"
    return dataset_id, scale, proc.returncode, elapsed, msg


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--roster", required=True, help="Path to frozen roster CSV")
    parser.add_argument("--scales", default="0.5,1,8", help="Comma-separated local half-Cauchy scales")
    parser.add_argument("--workers", type=int, default=6, help="Parallel R worker processes")
    parser.add_argument("--burnin", type=int, default=1000)
    parser.add_argument("--init-draws", type=int, default=1000)
    parser.add_argument("--max-draws", type=int, default=4000)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--rscript", default=os.environ.get("RSCRIPT", "Rscript"))
    parser.add_argument("--limit", type=int, default=0, help="Optional cap on number of datasets (0 = all)")
    args = parser.parse_args()

    repo_root = Path.cwd().resolve()
    study_dir = repo_root / "research" / "bslim-paper-scale-sweep-2026-12-14"
    worker_script = study_dir / "src" / "fit_worker.R"
    roster_csv = Path(args.roster).resolve()
    out_dir = Path(args.out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    scales = [float(x) for x in args.scales.split(",") if x.strip()]
    with roster_csv.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    if args.limit > 0:
        rows = rows[: args.limit]

    # Order jobs by replicate first so all 3 cells & all scales progress together
    # (allows early mid-run inspection of balanced subsets!)
    rows.sort(key=lambda r: (int(r["replicate"]), int(r["cell_id"])))
    all_jobs = [(r["dataset_id"], s) for r in rows for s in scales]
    pending = [(d, s) for (d, s) in all_jobs if not is_complete(out_dir, d, s, args.max_draws)]

    total = len(all_jobs)
    done_initial = total - len(pending)
    print(
        f"Sweep orchestrator: {total} total fits, {done_initial} already complete, "
        f"{len(pending)} pending | workers={args.workers} | scales={scales} | "
        f"burnin={args.burnin}, draws={args.init_draws}..{args.max_draws}",
        flush=True,
    )
    if not pending:
        print("All requested fits are already complete.", flush=True)
        return 0

    t_start = time.monotonic()
    completed = 0
    failed = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [
            pool.submit(
                run_job,
                args.rscript,
                worker_script,
                roster_csv,
                did,
                sc,
                args.burnin,
                args.init_draws,
                args.max_draws,
                out_dir,
                repo_root,
            )
            for (did, sc) in pending
        ]
        for fut in concurrent.futures.as_completed(futures):
            did, sc, rc, sec, msg = fut.result()
            completed += 1
            if rc != 0:
                failed += 1
            wall = time.monotonic() - t_start
            rate = completed / wall if wall > 0 else 0.0
            eta_min = (len(pending) - completed) / rate / 60.0 if rate > 0 else float("nan")
            if rc != 0 or completed <= 10 or completed % 10 == 0 or completed == len(pending):
                print(
                    f"[{done_initial + completed}/{total}] ({completed}/{len(pending)} new, "
                    f"elapsed={wall/60:.1f}m, ETA={eta_min:.1f}m) {msg}",
                    flush=True,
                )

    wall_total = time.monotonic() - t_start
    print(f"Finished {completed} fits in {wall_total/60:.1f} min | failures={failed}", flush=True)
    return 1 if failed > 0 else 0


if __name__ == "__main__":
    raise SystemExit(main())
