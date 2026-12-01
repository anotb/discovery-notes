# /// script
# requires-python = ">=3.13,<3.14"
# dependencies = ["numpy==2.5.2", "scipy==1.18.1"]
# ///
"""Replay a fixed-time step-size sweep and the independent controls in the bundled archive."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from refinement import HERE, check_files, evaluate
from tiny import run as dense_control


def read(name):
    return json.loads((HERE / "results" / name).read_bytes())


def validate_archive(sweeps, controls, summary):
    expected = {
        (j, r, c) for j in (2, 4, 5) for r in (10, 20) for c in (32, 64, 96, 128)
    }
    if set(sweeps) != {f"j{j}-r{r}-cap{c}" for j, r, c in expected}:
        raise ValueError("archive does not contain the full 24-case grid")
    for j, r, c in expected:
        case = sweeps[f"j{j}-r{r}-cap{c}"]
        if (case["star"], case["dt"], case["cap"]) != (j, 1 / r, c):
            raise ValueError("archive case labels disagree")
        if [(row["time"], row["steps"]) for row in case["rows"]] != [
            (0.4, 2 * r // 5),
            (0.8, 4 * r // 5),
        ]:
            raise ValueError("unexpected physical time or step count")
        if c == 128:
            for row in case["rows"]:
                reference = summary["cases"][str(j)]["times"][str(row["time"])]
                for field in ("connected", "original"):
                    if row[field] != reference[field][f"dt_{1 / r}"]:
                        raise ValueError("summary differs from full archive")
    for j, old in controls["prior_cap32_connected"].items():
        actual = [x["connected"] for x in sweeps[f"j{j}-r10-cap32"]["rows"]]
        if max(abs(a - b) for a, b in zip(actual, old)) > 1e-10:
            raise ValueError("archived coarse connectivity differs from earlier sweep")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--caps",
        type=int,
        nargs="+",
        choices=[32, 64, 96, 128],
        default=[32],
        help="bond dimensions for fresh runs; by default run six quick cap-32 cases",
    )
    parser.add_argument(
        "--full", action="store_true", help="recompute the entire 24-case archive"
    )
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    check_files()
    sweeps = read("sweeps.json")
    controls = read("controls.json")
    validate_archive(sweeps, controls, read("summary.json"))
    tiny = dense_control()
    if len(tiny) != 12:
        raise ValueError("missing dense control")
    max_dense = max(
        max(row["connectivity_abs_error"], row["staircase_abs_error"]) for row in tiny
    )
    for row, archive in zip(tiny, controls["dense_ten_link"]):
        if any(
            abs(row[f] - archive[f]) > 2e-12
            for f in ("exact_connected", "exact_original")
        ):
            raise ValueError("dense reference value changed")
    caps = list(dict.fromkeys([32, 64, 96, 128] if args.full else args.caps))
    jobs = [(j, r, c) for c in caps for r in (10, 20) for j in (2, 4, 5)]
    for control_job in ((2, 10, 32), (4, 10, 32), (5, 10, 32), (2, 10, 96)):
        if control_job not in jobs:
            jobs.append(control_job)
    results = {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        for job, case in zip(jobs, pool.map(evaluate, jobs)):
            j, r, c = job
            name = f"j{j}-r{r}-cap{c}"
            for i, (actual, archive) in enumerate(
                zip(case["rows"], sweeps[name]["rows"])
            ):
                if abs(actual["connected"] - archive["connected"]) > 2e-5:
                    raise ValueError(f"{name}: MPS connectivity differs from archive")
                if abs(actual["original"] - archive["original"]) > max(
                    2e-8, 0.002 * archive["original"]
                ):
                    raise ValueError(
                        f"{name}: MPS staircase value differs from archive"
                    )
                if (
                    c == 32
                    and r == 10
                    and abs(
                        actual["connected"]
                        - controls["prior_cap32_connected"][str(j)][i]
                    )
                    > 2e-5
                ):
                    raise ValueError(f"{name}: coarse connectivity control failed")
                if job == (2, 10, 96) and abs(
                    actual["original"] - controls["prior_cap96_J2_staircase"][i]
                ) > max(2e-8, 0.002 * archive["original"]):
                    raise ValueError("coarse staircase control failed")
            results[name] = case
            print(name, "passed", flush=True)
    report = {
        "dense_control_max_abs_error": max_dense,
        "checked_archive_cases": len(sweeps),
        "fresh_cases": results,
    }
    if args.report:
        args.report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(
        f"Validated 24 archived cases and {len(results)} fresh cases; dense maximum error {max_dense:.3g}."
    )


if __name__ == "__main__":
    main()
