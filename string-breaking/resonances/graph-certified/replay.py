# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1", "python-flint==0.9.0", "numba==0.68.1", "llvmlite==0.50.0"]
# ///
"""Recompute the endpoint probabilities and derive the two sign changes using integers."""

import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def derive(rows):
    probabilities = {}
    for row in rows:
        assert row["decimal_scale"] == 10**12
        key = row["star_coupling"], row["steps"]
        assert key not in probabilities
        lo, hi = row["lower_outward"], row["upper_outward"]
        assert 0 <= lo <= hi <= 10**12
        probabilities[key] = lo, hi
    gap = probabilities[4, 8][0] - probabilities[2, 8][1]
    print("All entries are integer multiples of 1e-12.")
    if len(rows) == 2:
        assert gap > 0
        print(json.dumps({"step_8_separation_lower": gap}, indent=2))
        return
    difference = {}
    for j in (2, 4, 5):
        p4 = probabilities[j, 4]
        p8 = probabilities[j, 8]
        difference[j] = (p8[0] - p4[1], p8[1] - p4[0])
    assert difference[2][1] < 0 < difference[4][0]
    assert difference[5][1] < 0
    assert gap > 59 * 10**10
    if any(row["cap"] == 256 for row in rows):
        assert gap > 6624 * 10**8
    print(
        json.dumps(
            {"step_8_separation_lower": gap, "step_8_minus_step_4": difference},
            indent=2,
        )
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--archived", action="store_true", help="check saved arithmetic only"
    )
    strength = parser.add_mutually_exclusive_group()
    strength.add_argument(
        "--quick", action="store_true", help="check eight-step separation at cap 32"
    )
    strength.add_argument(
        "--strong",
        action="store_true",
        help="use cap 256 for both step-eight resonance cases",
    )
    args = parser.parse_args()
    cap = 256 if args.strong else 128
    records = (
        (2, 4, 64, "js2-step4-cap64.json"),
        (4, 4, 64, "js4-step4-cap64.json"),
        (5, 4, 128, "js5-step4-cap128.json"),
        (2, 8, cap, f"js2-cap{cap}.json"),
        (4, 8, cap, f"js4-cap{cap}.json"),
        (5, 8, 192, "js5-step8-cap192.json"),
    )
    if args.quick:
        records = (
            (2, 8, 32, "pilot-js2-cap32.json"),
            (4, 8, 32, "pilot-js4-cap32.json"),
        )
    if args.archived:
        rows = []
        for j, steps, cap, filename in records:
            row = json.loads((HERE / filename).read_bytes())
            assert (row["star_coupling"], row["steps"], row["cap"]) == (j, steps, cap)
            rows.append(row)
    else:
        from control import check
        from compare import evaluate

        check()
        rows = [evaluate(j, cap, steps) for j, steps, cap, _ in records]
    derive(rows)
