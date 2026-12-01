"""Evaluate one frozen nominal layout on prespecified wind and wake scenarios."""

from pathlib import Path
import json
import hashlib
import numpy as np
from optimize import ROOT, DEBO, ANGLES, ROSE, WS
from relocate import simple


def check(path):
    candidate = np.asarray(json.loads(path.read_text()))
    cases = [
        ("nominal", 0, 1, 1),
        ("wind direction -0.5 deg", -0.5, 1, 1),
        ("wind direction +0.5 deg", 0.5, 1, 1),
        ("wind direction -2 deg", -2, 1, 1),
        ("wind direction +2 deg", 2, 1, 1),
        ("all wind speeds -3%", 0, 0.97, 1),
        ("all wind speeds +3%", 0, 1.03, 1),
        ("wake expansion -10%", 0, 1, 0.9),
        ("wake expansion +10%", 0, 1, 1.1),
    ]
    out = {}
    for name, angle, speed, k in cases:

        def aep(layout):
            return (
                simple(
                    layout, ANGLES - np.deg2rad(angle), ROSE, WS * speed, 0.0324555 * k
                )
                * 1000
            )

        a, b = aep(DEBO), aep(candidate)
        out[name] = {"parent_mwh": a, "candidate_mwh": b, "gain_mwh": b - a}
    data = {
        "candidate_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "scenarios": out,
    }
    (ROOT / "sensitivity.json").write_text(json.dumps(data, indent=2))
    print([(k, round(v["gain_mwh"], 1)) for k, v in out.items()], flush=True)


if __name__ == "__main__":
    import sys

    check(Path(sys.argv[1]))
