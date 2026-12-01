# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy", "scipy", "shapely>=2", "pyyaml"]
# ///
"""Verify all 360 improvements and replay the two counterexamples between tabulated directions."""

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
from shapely.geometry import Polygon
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from upstream import DEFAULT_CACHE, fetch
from verify import geometry

HASH = "2b7db095169e3bfce44381c1af987c5ba8575deadb83f5999773a7a951472255"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=DEFAULT_CACHE)
    args = parser.parse_args()
    fetch(args.cache)
    spec = importlib.util.spec_from_file_location(
        "provided_model", args.cache / "provided_model.py"
    )
    original = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(original)
    layout = (HERE / "coordinates.json").read_bytes()
    if hashlib.sha256(layout).hexdigest() != HASH:
        raise ValueError("Candidate file checksum differs")
    candidate = np.asarray(json.loads(layout))
    parent = original.getTurbLocYAML(args.cache / "debo.yaml")[0]
    direction, marginal, speeds, conditional, *_ = original.getWindRoseYAML(
        args.cache / "iea37-windrose-cs4.yaml"
    )
    ci, co, rated, watts, diameter = original.getTurbAtrbtYAML(
        args.cache / "iea37-10mw.yaml"
    )
    boundaries = yaml.safe_load((args.cache / "iea37-boundary-cs4.yaml").read_text())[
        "boundaries"
    ]
    polygons = {key: Polygon(vertices) for key, vertices in boundaries.items()}
    if not np.array_equal(direction, np.arange(360.0)) or not np.all(marginal > 0):
        raise ValueError("Unexpected source wind grid")
    expected = json.loads((HERE / "direct.json").read_text())

    def compute(layout, angles, probabilities, speed_laws):
        return original.calcAEPcs3(
            layout,
            probabilities,
            speeds,
            speed_laws,
            angles,
            diameter,
            ci,
            co,
            rated,
            watts,
        )

    for name, array in [("parent", parent), ("candidate", candidate)]:
        print(name, geometry(array, polygons, diameter), flush=True)
    difference = compute(candidate, direction, marginal, conditional) - compute(
        parent, direction, marginal, conditional
    )
    np.testing.assert_allclose(
        difference, expected["per_direction_mwh_gain"], rtol=0, atol=2e-6
    )
    if not np.all(difference > 0):
        raise ValueError("Directional dominance fails")
    print("Annual energy gain (MWh)", float(difference.sum()))
    print("Weakest weighted degree gain (MWh)", float(difference.min()))
    print(
        "Weakest conditional degree gain (MWh/year)",
        float((difference / marginal).min()),
    )

    stress = json.loads((HERE / "offgrid.json").read_text())
    values = np.asarray(stress["negative_examples"])
    bearings = values[:, 0]
    low = bearings.astype(int)
    frac = (bearings - low)[:, None]
    speed_laws = (1 - frac) * conditional[low] + frac * conditional[(low + 1) % 360]
    unit_frequency = np.ones_like(bearings)
    delta = compute(candidate, bearings, unit_frequency, speed_laws) - compute(
        parent, bearings, unit_frequency, speed_laws
    )
    np.testing.assert_allclose(delta, values[:, 1], atol=2e-5, rtol=0)
    print(
        "Between-grid counterexamples (degrees, conditional MWh/year)",
        list(zip(bearings.tolist(), delta.tolist())),
    )


if __name__ == "__main__":
    main()
