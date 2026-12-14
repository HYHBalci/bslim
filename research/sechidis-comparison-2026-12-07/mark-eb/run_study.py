"""Produce fresh native B-SLIM banks and run the paired comparison."""

import argparse
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, ThreadPoolExecutor, wait
import os
from pathlib import Path
import subprocess
import sys
import time


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
WORK = ROOT / "tmp" / "mark-eb-issue-5"
FIRST, LAST = 7001, 7350


def native_fits(first, last, workers, work, rscript):
    script = HERE.parent / "native-pilot" / "fit_trials.R"
    env = os.environ | {
        "LC_ALL": "C",
        "BSLIM_PILOT_WORK": str(work),
        "BSLIM_PILOT_PARTICIPANTS": "1",
        "BSLIM_PILOT_LOAD_ONLY": "0",
        "BSLIM_PILOT_RECHECK": "0",
    }
    # The reproducibility archive includes snapshots of the two sibling sources.
    for name in ("ENGINE", "BANDS"):
        snapshot = HERE / "native_dependencies" / f"{name.lower()}.R"
        if snapshot.exists():
            env.setdefault(f"BSLIM_PILOT_{name}", str(snapshot))

    def run(start):
        log = work / f"fit-worker-{start}.log"
        command = [rscript, "--vanilla", str(script), str(start), str(last), str(workers)]
        with log.open("ab") as stream:
            stream.write(("\n" + repr(command) + "\n").encode())
            stream.flush()
            result = subprocess.run(command, cwd=ROOT, env=env, stdout=stream, stderr=subprocess.STDOUT)
        if result.returncode:
            raise RuntimeError(f"R worker {start} failed ({result.returncode}). See {log}")
        print(f"Native worker {start} completed", flush=True)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(run, range(first, min(last + 1, first + workers))))


def score(task):
    from native_eb import score_trial

    trial, work = task
    score_trial(trial, work)
    return trial


def score_fits(ids, work, workers, watch_seconds):
    pending = set(ids)
    running = set()
    deadline = time.monotonic() + watch_seconds
    with ProcessPoolExecutor(max_workers=workers) as pool:
        while pending or running:
            ready = [trial for trial in sorted(pending) if (work / f"fit-{trial:03}.json").is_file()]
            for trial in ready[:max(0, workers - len(running))]:
                running.add(pool.submit(score, (trial, work)))
                pending.remove(trial)
            if running:
                done, running = wait(running, return_when=FIRST_COMPLETED, timeout=1.)
                for task in done:
                    print(f"Scored trial {task.result()}", flush=True)
            elif pending:
                if time.monotonic() >= deadline:
                    sys.exit(f"Native banks are missing for {len(pending)} trials, starting at {min(pending)}.")
                time.sleep(2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("fit", "score"))
    parser.add_argument("--first", type=int, default=FIRST)
    parser.add_argument("--last", type=int, default=LAST)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--watch-seconds", type=int, default=0, help="Wait for active native fit workers")
    parser.add_argument("--work", type=Path, default=WORK)
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    if not ((args.first == args.last == 0) or FIRST <= args.first <= args.last <= LAST):
        parser.error(f"Use fixture 0 or fresh trial IDs {FIRST}–{LAST}")
    if args.workers < 1 or args.watch_seconds < 0:
        parser.error("Use positive workers and a nonnegative watch time")
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    for name in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "BLIS_NUM_THREADS"):
        os.environ[name] = "1"

    if args.stage == "fit":
        native_fits(args.first, args.last, args.workers, work, args.rscript)
        return

    score_fits(range(args.first, args.last + 1), work, args.workers, args.watch_seconds)


if __name__ == "__main__":
    main()
