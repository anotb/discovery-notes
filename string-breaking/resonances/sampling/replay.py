# /// script
# requires-python = ">=3.13,<3.14"
# dependencies = ["numpy==2.5.2", "scipy==1.18.1"]
# ///
"""Replay the second-resonance raw-gate controls and snapshot measurements."""

import argparse
import json
import os
import sys

from make_input import DESTINATION, HERE, MODEL

sys.path.insert(0, str(MODEL / "connectivity" / "sampling"))


def verify_replay(rows, archive):
    archived = {row["step"]: row for row in json.loads((HERE / archive).read_bytes())}
    for row in rows:
        expected = archived[row["step"]]
        assert (
            abs(row["mps_original_projector"] - expected["mps_original_projector"])
            < 5e-7
        )
        for event, result in row["events"].items():
            low, high = expected["events"][event]["interval"]
            assert low <= result["fraction"] <= high


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full", action="store_true", help="Regenerate all sampled archives."
    )
    args = parser.parse_args()
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[name] = "1"

    from sample_connectivity import run
    from validate_raw import run_checks

    print(json.dumps(run_checks(), indent=2))
    case = json.loads(DESTINATION.read_bytes())
    order, basis = "order-vertical-2", "vertical-2"
    steps = [1, 2, 4, 6, 8] if args.full else [8]
    pilot = run(case, 96, steps, order, basis, 12000, 26120101, True, None, 0)
    verify_replay(pilot, "tree-96.json")
    if args.full:
        refined = run(
            case, 192, [4, 6, 8], order, basis, 12000, 26120102, True, None, 0
        )
        verify_replay(refined, "tree-192.json")
    parity = run(case, 96, [8], order, basis, 2048, 26120103, False, None, 0)
    verify_replay(parity, "no-matter-96.json")
    fixed_sector = json.loads((MODEL / "no-matter" / "results.json").read_bytes())[
        "steps"
    ][7]
    assert parity[0]["events"]["disconnected"]["count"] == 0
    low, high = parity[0]["events"]["any_shortest"]["interval"]
    assert low <= fixed_sector["p_any_shortest"] <= high
    assert abs(parity[0]["mps_original_projector"] - fixed_sector["p_original"]) < 5e-7
    print("Second-resonance sampling replay passed.")


if __name__ == "__main__":
    main()
