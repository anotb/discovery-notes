# /// script
# requires-python = "==3.12.*"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1", "numba==0.68.1", "shapely==2.2.0", "pyyaml==6.0.4"]
# ///
"""Regenerate the three rounds in a separate work directory. The final file is candidate.json."""

import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from upstream import fetch


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--workdir",
        type=Path,
        help="A new directory for simulation inputs and outputs.",
    )
    args = parser.parse_args()
    if args.workdir:
        work = args.workdir.resolve()
        work.mkdir(parents=True, exist_ok=False)
    else:
        work = Path(tempfile.mkdtemp(prefix="iea37-cs4-search-"))
    fetch(work)
    for name in ("optimize.py", "relocate.py", "sensitivity.py"):
        shutil.copyfile(HERE / name, work / name)
    print(f"Replay directory: {work}", flush=True)

    def run(script, *argv):
        subprocess.run([sys.executable, script, *argv], cwd=work, check=True)

    run("optimize.py", "--iter", "180")
    previous = "polish.json"
    best_aep = json.loads((work / "polish-result.json").read_text())["final_gwh"]
    for prefix in ("", "second-", "third-"):
        run("relocate.py", "--input", previous, "--prefix", prefix)
        trials = json.loads((work / f"{prefix}relocate_trials.json").read_text())
        valid = [
            (t["final_gwh"], i)
            for i, t in enumerate(trials)
            if t["checks"]["all_points_covered"] and t["checks"]["min_spacing_m"] >= 396
        ]
        if valid:
            score, index = max(valid)
            if score > best_aep:
                previous, best_aep = f"{prefix}region-{index}.json", score
    shutil.copyfile(work / previous, work / "candidate.json")
    run("sensitivity.py", "candidate.json")


if __name__ == "__main__":
    main()
