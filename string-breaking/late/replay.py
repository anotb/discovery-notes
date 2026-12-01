# /// script
# requires-python = ">=3.13,<3.14"
# dependencies = ["numpy==2.5.2", "scipy==1.18.1"]
# ///
"""Replay both eight-step encodings and the dense controls against the archived refinements."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import sys
import tempfile

from late import ROOT, INPUT, sha
from small_control import main as dense_control
from test_terminal import main as terminal_control


def check_one(tree, cap, output, archive):
    proc = subprocess.run(
        [
            sys.executable,
            str(ROOT / "late.py"),
            "--tree",
            tree,
            "--cap",
            str(cap),
            "--folder",
            str(output),
        ],
        capture_output=True,
        text=True,
    )
    if proc.returncode:
        raise RuntimeError(proc.stderr or proc.stdout)
    name = f"order-{tree}-{cap}-8"
    rows = json.loads((output / f"{name}.json").read_bytes())
    values = [r["p"] for r in rows]
    if any(abs(a - b) > 0.5e-6 for a, b in zip(values, [0.843432, 0.506267])):
        raise RuntimeError(f"{name}: published control mismatch")
    if abs(values[3] - 0.061877) > 3e-6:
        raise RuntimeError(f"{name}: disagrees with the four-step calculation")
    old = [r["p"] for r in archive[name]["steps"]]
    if max(abs(x / y - 1) for x, y in zip(values[4:], old[4:])) > 0.005:
        raise RuntimeError(
            f"{name}: late-time replay differs from archived values by over 0.5%"
        )
    return {
        "name": name,
        "probabilities": values,
        "p8_over_p6": values[7] / values[5],
        "p8_over_p7": values[7] / values[6],
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cap", type=int, choices=(192, 256), default=192)
    p.add_argument("--report", type=Path)
    args = p.parse_args()
    if sha(INPUT) != "0527cb5090dd5420a6169f0fc7b34394f0aac0c7aac686534ba9847ad7538541":
        raise ValueError("instance checksum mismatch")
    d = dense_control()
    terminal_control()
    archive = json.loads((ROOT / "results" / "sweeps.json").read_bytes())
    with (
        tempfile.TemporaryDirectory() as temp,
        ThreadPoolExecutor(max_workers=2) as pool,
    ):
        fs = [
            pool.submit(check_one, tree, args.cap, Path(temp), archive)
            for tree in ("none", "vertical-2")
        ]
        runs = [f.result() for f in fs]
    relative = abs(runs[0]["probabilities"][-1] / runs[1]["probabilities"][-1] - 1)
    if relative > 0.01 or not all(
        r["p8_over_p6"] < 0.05 and r["p8_over_p7"] < 1.0 for r in runs
    ):
        raise RuntimeError("eight-step direction/convergence check failed")
    report = {
        "max_dense_control_error": max(v["abs_error"] for v in d["controls"]),
        "cross_encoding_relative_step8_difference": relative,
        "runs": runs,
    }
    encoded = json.dumps(report, indent=2)
    if args.report:
        args.report.write_text(encoded + "\n")
    print(encoded)


if __name__ == "__main__":
    main()
