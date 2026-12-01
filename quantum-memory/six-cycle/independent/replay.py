"""Build the independent counter, certify its controls, and compare both six-cycle schedules."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import stim
from model import baseline, export, geometry, load_schedule

ROOT = Path(__file__).resolve().parent
EXPECTED = {"baseline-X": 9135, "baseline-Z": 7470, "candidate-X": 8946, "candidate-Z": 7640}
SUBMISSION_SHA = "c9fb5e53cf90f2a56b96ad2783552a1d40d1ad6b923fbe061864f84794b097f1"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--smoke", action="store_true", help="check model construction, schema, and brute-force controls")
    ap.add_argument("--jobs", type=int, default=2, help="basis searches to run simultaneously")
    ap.add_argument("--threads", type=int, default=4, help="OpenMP threads for each basis search")
    ap.add_argument("--schedule", type=Path, default=ROOT.parent / "schedule.json")
    ap.add_argument("--report", type=Path)
    args = ap.parse_args()
    if min(args.jobs, args.threads) < 1:
        ap.error("jobs and threads must be positive")
    candidate = load_schedule(args.schedule)
    sha = hashlib.sha256(args.schedule.read_bytes()).hexdigest()
    if sha != SUBMISSION_SHA:
        ap.error("schedule checksum does not match the published 1,296-byte candidate")
    bad = baseline()
    bad["sx"][0] = [0] * 6
    try:
        geometry(bad)
    except ValueError:
        pass
    else:
        raise RuntimeError("invalid control schedule accepted")
    compiler = shutil.which(os.environ.get("CXX", "g++"))
    if compiler is None:
        raise SystemExit("install a C++20 compiler with OpenMP, or specify CXX")
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        exe = work / "count"
        subprocess.run([compiler, "-std=c++20", "-O3", "-march=native", "-fopenmp",
                        str(ROOT / "count.cpp"), "-o", str(exe)], check=True)
        controls = subprocess.run([sys.executable, str(ROOT / "controls.py"), str(exe)],
                                  capture_output=True, check=True, text=True)
        report = {"sha256": sha, "stim": stim.__version__, "rejected_invalid_schedule": True,
                  "brute_force_controls": json.loads(controls.stdout), "sectors": {}}
        for case, schedule in (("baseline", baseline()), ("candidate", candidate)):
            for basis in "XZ":
                name = f"{case}-{basis}"
                n = export(schedule, basis, work / f"{name}.cols")
                if n != 2790:
                    raise ValueError(f"{name}: got {n} merged columns")
                report["sectors"][name] = {"detectors": 315, "observables": 8, "columns": n}
        if not args.smoke:
            def certify(name):
                run = subprocess.run([str(exe), f"{name}.cols", "9", str(args.threads)], cwd=work,
                                     capture_output=True, check=True, text=True)
                log = json.loads(run.stdout)
                if log["weights"] != [0] * 9 + [EXPECTED[name]] or log["anchor_range"] != [0, 2790]:
                    raise ValueError(f"wrong minimum or multiplicity for {name}: {log}")
                return name, log
            with ThreadPoolExecutor(max_workers=min(args.jobs, 4)) as pool:
                for name, log in pool.map(certify, EXPECTED):
                    report["sectors"][name].update(log)
            report["minimum_fault_sets"] = {"baseline": sum(report["sectors"][f"baseline-{b}"]["weights"][9] for b in "XZ"),
                                             "candidate": sum(report["sectors"][f"candidate-{b}"]["weights"][9] for b in "XZ")}
    encoded = json.dumps(report, indent=2) + "\n"
    if args.report:
        args.report.write_text(encoded)
    print(encoded, end="")


if __name__ == "__main__":
    main()
