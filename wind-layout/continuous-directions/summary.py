"""Require every angular sector to pass, then round all reported bounds outwards."""

from fractions import Fraction as F
from hashlib import sha256
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def sourcehash(path):
    return sha256((HERE / path).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def main(ledger=None, checks=None):
    rows = {}
    tests = leaves = 0
    lower = None
    deepest = 0
    for line in (ledger or HERE / "final-sectors.txt").read_text().splitlines():
        rec = line.split()
        assert len(rec) == 8
        i, edges, n, l, d, bad = map(int, rec[:6])
        g = float(rec[6])
        gap = F(rec[7])
        assert math.isfinite(g)
        assert (
            0 <= i < 360
            and i not in rows
            and edges <= 3240
            and 0 < edges
            and 0 < l
            and n == 2 * l - 1
            and 0 <= d <= 27
            and bad == 0
            and gap == 0
        )
        g = F.from_float(g)
        assert g > F("7.18")
        rows[i] = g
        tests += n
        leaves += l
        deepest = max(deepest, d)
        lower = g if lower is None else min(g, lower)
    assert set(rows) == set(range(360))
    normalized = lower / F("1.0000000005")
    assert normalized > F("7.18")
    control = (checks or json.loads((HERE / "controls.json").read_text()))[
        "point_and_interval_controls"
    ]["266.204638"]["linear_mix_raw"]
    exact_upper = F(control[1], 10**9)
    norm_upper = exact_upper / F("0.9999999995")
    result = {
        "input_sha256": sourcehash("coordinates.json"),
        "verifier_sha256": sourcehash("verify.cpp"),
        "generator_sha256": sourcehash("prepare.py"),
        "sectors": 360,
        "closed_bearing_range_degrees": [0, 360],
        "adaptive_closed_cells": leaves,
        "tested_cells": tests,
        "maximum_subdivision_depth": deepest,
        "uncertified_cells": 0,
        "annual_MWh_scale": 10**9,
        "worst_raw_endpoint_lower_floor": math.floor(lower * 10**9),
        "worst_normalized_endpoint_lower_floor": math.floor(normalized * 10**9),
        "witness_degrees": "266.204638",
        "raw_linear_mix_witness_upper": math.ceil(exact_upper * 10**9),
        "renormalized_raw_mix_witness_upper": math.ceil(norm_upper * 10**9),
    }
    return result


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
