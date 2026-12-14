"""Run fresh B-SLIM chains at every scale on the 350 archived datasets."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import shutil
import subprocess
import time


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WORK = ROOT / "tmp" / "bslim-full-scale-refits-20261211"


def resolve_rscript(requested):
    resolved = shutil.which(requested)
    if resolved:
        return resolved
    explicit = Path(requested).expanduser()
    if explicit.is_file():
        return str(explicit.resolve())
    if requested == "Rscript" and os.name == "nt":
        installations = Path(os.environ.get("ProgramFiles", "C:/Program Files")) / "R"
        candidates = sorted(installations.glob("R-*/bin/Rscript.exe"), reverse=True)
        if candidates:
            return str(candidates[0])
    raise FileNotFoundError("Rscript was not found. Set RSCRIPT or pass --rscript with its executable path.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--first", type=int, default=7001)
    parser.add_argument("--last", type=int, default=7350)
    parser.add_argument("--require-nuisance", action="store_true")
    parser.add_argument("--rscript", default=os.environ.get("RSCRIPT", "Rscript"),
                        help="Rscript executable, otherwise RSCRIPT, PATH or a Windows R installation")
    args = parser.parse_args()
    assert 7001 <= args.first <= args.last <= 7350 and args.workers > 0
    WORK.mkdir(parents=True, exist_ok=True)
    env = os.environ | {"LC_ALL": "C", "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1",
                        "MKL_NUM_THREADS": "1", "BLIS_NUM_THREADS": "1"}
    if args.require_nuisance:
        env["BSLIM_REQUIRE_NUISANCE"] = "1"
    rscript = resolve_rscript(args.rscript)

    def worker(index):
        ids = range(args.first + index, args.last + 1, args.workers)
        command = [rscript, "--vanilla", str(HERE / "fit_full_sweep.R"), ",".join(map(str, ids))]
        log = WORK / f"worker-{index}.log"
        if not len(ids):
            return
        for attempt in range(3):
            with log.open("a", encoding="utf-8") as stream:
                result = subprocess.run(command, cwd=ROOT, env=env, stdout=stream, stderr=subprocess.STDOUT)
            if result.returncode == 0:
                print(f"Full-refit worker {index} completed", flush=True)
                return
            print(f"Worker {index} attempt {attempt + 1} failed. Retrying from checkpoints.", flush=True)
            time.sleep(2)
        raise RuntimeError(f"Native worker {index} failed. See {log}")

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(worker, range(args.workers)))


if __name__ == "__main__":
    main()
