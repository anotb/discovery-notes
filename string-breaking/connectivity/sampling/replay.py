# /// script
# requires-python = ">=3.13,<3.14"
# dependencies = ["numpy==2.5.2", "scipy==1.18.1"]
# ///
"""Replay the graph controls and the four-step shuffled-link comparison."""

import argparse
import json
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent


def verify_replay(rows, archive):
    archived = json.loads((HERE / archive).read_bytes())
    for row, expected in zip(rows, archived, strict=True):
        assert row["step"] == expected["step"]
        assert (
            abs(row["mps_original_projector"] - expected["mps_original_projector"])
            < 5e-7
        )
        for event, result in row["events"].items():
            low, high = expected["events"][event]["interval"]
            assert low <= result["fraction"] <= high
        if "link_shuffle_control" in row:
            fraction = row["link_shuffle_control"]["mean_connected_fraction"]
            assert 0.02 < fraction < 0.05


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full", action="store_true", help="Also replay both high-cap archives."
    )
    args = parser.parse_args()
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[name] = "1"

    from sample_connectivity import MODEL, run
    from validate import run_checks

    case = json.loads((MODEL / "inputs" / "lgt49-t4-cap33.json").read_bytes())
    run_checks(case)
    modest = run(case, 64, [4], "column", "none", 12000, 26113009, True, None, 10)
    verify_replay(modest, "control-link-shuffle.json")
    if args.full:
        tree = run(
            case,
            192,
            [2, 4],
            "order-vertical-2",
            "vertical-2",
            24000,
            26113004,
            True,
            None,
            0,
        )
        verify_replay(tree, "tree-192.json")
        physical = run(
            case, 384, [2, 4], "order-none", "none", 24000, 26113003, True, None, 0
        )
        verify_replay(physical, "physical-384.json")
    print("Sampling replay passed.")


if __name__ == "__main__":
    main()
