# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy", "scipy", "shapely>=2", "pyyaml"]
# ///
"""Check original Gaussian-wake AEP, turbine spacing, farm boundaries and energy metadata."""

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy.spatial.distance import pdist
from shapely.geometry import Point, Polygon
import yaml

from upstream import DEFAULT_CACHE, fetch

HERE = Path(__file__).resolve().parent


def geometry(x, polygons, diameter):
    if x.shape != (81, 2) or not np.isfinite(x).all():
        raise ValueError("Expected 81 finite turbine centers")
    zones = []
    for xy in x:
        where = [k for k, polygon in polygons.items() if polygon.covers(Point(xy))]
        if len(where) != 1:
            raise ValueError(f"Center {xy} is not in exactly one permitted polygon")
        zones.append(where[0])
    spacing = float(pdist(x).min())
    if spacing < 2 * diameter:
        raise ValueError("Minimum spacing violated")
    return {
        "turbines": len(x),
        "minimum_spacing_m": spacing,
        "minimum_boundary_clearance_m": min(
            polygons[k].boundary.distance(Point(c)) for k, c in zip(zones, x)
        ),
        "allocation": {k: zones.count(k) for k in polygons},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cache",
        type=Path,
        default=DEFAULT_CACHE,
        help="Directory for pinned upstream inputs.",
    )
    args = parser.parse_args()
    fetch(args.cache)
    spec = importlib.util.spec_from_file_location(
        "provided_model", args.cache / "provided_model.py"
    )
    model = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(model)
    direction, freq, speeds, probs, *_ = model.getWindRoseYAML(
        args.cache / "iea37-windrose-cs4.yaml"
    )
    ci, co, rated, watts, diameter = model.getTurbAtrbtYAML(
        args.cache / "iea37-10mw.yaml"
    )
    boundaries = yaml.safe_load((args.cache / "iea37-boundary-cs4.yaml").read_text())[
        "boundaries"
    ]
    polygons = {name: Polygon(vertices) for name, vertices in boundaries.items()}
    cases = [("parent", args.cache / "debo.yaml"), ("candidate", HERE / "layout.yaml")]
    result = {}
    for name, path in cases:
        points = model.getTurbLocYAML(path)[0]
        result[name] = geometry(points, polygons, diameter)
        by_direction = model.calcAEPcs3(
            points, freq, speeds, probs, direction, diameter, ci, co, rated, watts
        )
        result[name]["aep_mwh_per_year"] = float(by_direction.sum())
        if name == "candidate":
            same_points = np.array(json.loads((HERE / "coordinates.json").read_text()))
            if not np.array_equal(points, same_points):
                raise ValueError("YAML and JSON coordinates differ")
            meta = yaml.safe_load(path.read_text())["definitions"]["plant_energy"][
                "properties"
            ]["annual_energy_production"]
            if meta["units"] != "MWh" or not np.isclose(
                meta["default"], by_direction.sum(), rtol=0, atol=1e-5
            ):
                raise ValueError(
                    "Candidate annual energy metadata differs from recalculated AEP"
                )
            np.testing.assert_allclose(meta["binned"], by_direction, rtol=0, atol=1e-5)
    result["delta_mwh_per_year"] = (
        result["candidate"]["aep_mwh_per_year"] - result["parent"]["aep_mwh_per_year"]
    )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
