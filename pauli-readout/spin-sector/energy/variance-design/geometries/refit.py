"""Optionally refit one frozen schedule from its signed, geometry-specific coefficients."""
import argparse
import importlib.util
import json
from pathlib import Path

# Older upstream helpers also import a module named "verify".
spec = importlib.util.spec_from_file_location("geometry_replay", Path(__file__).with_name("verify.py"))
replay = importlib.util.module_from_spec(spec)
spec.loader.exec_module(replay)
import numpy as np
import fit


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("bond", help="bond length as recorded, e.g. 1.11")
    ap.add_argument("settings", choices=("32", "131"))
    ap.add_argument("--extension", action="store_true")
    args = ap.parse_args()
    root = replay.HERE / "extension" if args.extension else replay.HERE
    freeze = json.loads((root / "freeze.json").read_bytes())
    row = freeze["geometries"][args.bond]
    source = root / "inputs" / (args.bond + ".json")
    replay.require(replay.digest(source) == row["source_sha256"], "input differs")
    # The original fitter's file reader expects the Bravyi archive. Supply the
    # checked PennyLane coefficient table through that reader for this process.
    fit.read = lambda mol, path: (replay.read_block(path), 12)
    arr = fit.construct(source, freeze["axes"][args.settings])
    record = row["panels"][args.settings]
    with np.load(root / "frozen" / record["file"], allow_pickle=False) as ref:
        print("Maximum absolute score difference (Ha)", np.max(np.abs(arr["scores"] - ref["scores"])))
        print("Equal-shot training variance (Ha²), refit and frozen",
              float(arr["training_uniform_variance"]), float(ref["training_uniform_variance"]))
        for key in ("uniform", "bounded", "trained"):
            print(key, "maximum difference in shots per setting", np.max(np.abs(arr[key] - ref[key])))
    print("Maximum fit residual (Ha)", float(arr["full_sector_residual"]))


if __name__ == "__main__":
    main()
