"""Package the frozen code, validated fixture, and scored comparison checkpoints."""

from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

from run_study import FIRST, HERE, LAST, ROOT, WORK


def build_archive():
    data = HERE / "results"
    protocol = json.loads((data / "protocol.json").read_bytes())
    output = ROOT / "output" / "pdf" / "sechidis-comparison-2026-12-07"
    report = output / "mark-eb-cate-comparison.pdf"
    archive_path = output / "mark-eb-code-and-results.zip"
    rename = {
        "../bcf-linear/R/subgroup/bands.R": "bands.R",
        "../bcf-linear/research-proposals/issue-4/boundary-precision/q-audit/high-dimensional/"
        "cate-projection/hillclimb/native/engine.R": "engine.R",
    }
    sources = []
    for path, digest in protocol["sha256"].items():
        snapshot = HERE / "native_dependencies" / rename[path] if path in rename else None
        source = snapshot if snapshot is not None and snapshot.exists() else ROOT / path
        if sha256(source.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Protocol source differs from the frozen version: {path}")
        name = snapshot.relative_to(ROOT) if snapshot is not None else Path(path)
        sources.append((source, name.as_posix()))

    files = [HERE / name for name in ("README.md", "requirements.txt", "make_report.py", "package_results.py")]
    files += [HERE.parent / "native-pilot-overview.tex", report]
    files += [data / name for name in (
        "protocol.json", "numerical_verification.json", "fresh_sensitivity.json", "comparison.csv",
        "paired_differences.csv", "selected_intervals.csv.gz", "paired_trial_metrics.csv", "stratum_coverage.csv",
        "prior_fits.csv", "numerical_diagnostics.csv", "parameter_trajectories.jsonl.gz",
        "fcr-and-width.pdf", "fcr-and-width.png", "fitted-priors.pdf", "fitted-priors.png",
    )]
    files += [WORK / f"fit-000.{extension}" for extension in ("bin", "json")]
    files += [WORK / f"eb-{trial:03}.json" for trial in range(FIRST, LAST + 1)]
    sources.extend((path, path.relative_to(ROOT).as_posix()) for path in files)

    staging = archive_path.with_suffix(".tmp")
    with ZipFile(staging, "w", ZIP_DEFLATED, compresslevel=6) as archive:
        for path, name in sources:
            archive.write(path, name)
    with ZipFile(staging) as archive:
        if archive.testzip() is not None or len(archive.namelist()) != len(sources):
            raise ValueError("Invalid reproduction archive")
    staging.replace(archive_path)
    print(archive_path)


if __name__ == "__main__":
    build_archive()
