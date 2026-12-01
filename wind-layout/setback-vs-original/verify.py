# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy", "scipy", "shapely>=2", "pyyaml"]
# ///
"""Replay setback layouts with the hash-pinned upstream IEA Gaussian evaluator."""
import gzip
import hashlib
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial.distance import pdist
from shapely.geometry import Point, Polygon
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from upstream import DEFAULT_CACHE, fetch

EXPECTED_DEBO = 2913220.604170285
CASES = [
    ("1.1m", 1.0),
    ("4.1m", 4.0),
    ("5.0375m", 5.0),
    ("5.1m-failed", 5.0),  # Failed on AEP, but still checked against the 5 m physical rule.
]


def main():
    fetch(DEFAULT_CACHE)
    spec = importlib.util.spec_from_file_location(
        "provided_model", DEFAULT_CACHE / "provided_model.py"
    )
    model = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(model)
    direction, freq, speeds, probs, *_ = model.getWindRoseYAML(
        DEFAULT_CACHE / "iea37-windrose-cs4.yaml"
    )
    ci, co, rated, watts, diameter = model.getTurbAtrbtYAML(
        DEFAULT_CACHE / "iea37-10mw.yaml"
    )
    boundary_data = yaml.safe_load(
        (DEFAULT_CACHE / "iea37-boundary-cs4.yaml").read_text()
    )["boundaries"]
    names = list(boundary_data)
    polygons = [Polygon(boundary_data[name]) for name in names]
    debo = model.getTurbLocYAML(DEFAULT_CACHE / "debo.yaml")[0]
    debo_aep = float(model.calcAEPcs3(
        debo, freq, speeds, probs, direction, diameter, ci, co, rated, watts
    ).sum())
    if abs(debo_aep - EXPECTED_DEBO) > 1e-5:
        raise AssertionError(f"DEBO replay mismatch: {debo_aep}")

    results = json.loads((HERE / "results.json").read_text())
    verified = {}
    for label, physical_margin in CASES:
        coord_file = HERE / f"layout-{label}.json"
        raw = coord_file.read_bytes()
        x = np.asarray(json.loads(raw), dtype=float)
        if x.shape != (81, 2) or not np.isfinite(x).all():
            raise AssertionError(f"Bad coordinate array for {label}")
        assigned = []
        for xy in x:
            hits = [i for i, poly in enumerate(polygons) if poly.covers(Point(xy))]
            if len(hits) != 1:
                raise AssertionError(f"{label}: turbine in {len(hits)} polygons")
            assigned.append(hits[0])
        edge_clearance = np.asarray([
            polygons[k].boundary.distance(Point(xy)) for xy, k in zip(x, assigned)
        ])
        inward = [poly.buffer(-physical_margin) for poly in polygons]
        in_buffer = np.asarray([
            inward[k].covers(Point(xy)) for xy, k in zip(x, assigned)
        ])
        pair_dist = pdist(x)
        min_spacing = float(pair_dist.min())
        min_edge = float(edge_clearance.min())
        if not in_buffer.all() or min_spacing < 396.0 + physical_margin - 1e-8:
            raise AssertionError(f"{label}: physical buffer/spacing failure")

        cert_path = HERE / f"certificate-{label}.json.gz"
        with gzip.open(cert_path, "rt", encoding="utf-8") as f:
            cert = json.load(f)
        if len(cert["point_clearance_certificate"]) != 81:
            raise AssertionError(f"{label}: point certificate is incomplete")
        if len(cert["all_3240_pair_certificate"]) != 3240:
            raise AssertionError(f"{label}: pair certificate is incomplete")
        cert_points = cert["point_clearance_certificate"]
        cert_pairs = cert["all_3240_pair_certificate"]
        for i, p in enumerate(cert_points):
            if p["turbine"] != i or abs(p["clearance_m"] - edge_clearance[i]) > 1e-7:
                raise AssertionError(f"{label}: point certificate mismatch at {i}")
        # pdist order is lexicographic (i,j), matching the saved all-pairs list.
        for q, ((i, j), d) in enumerate(zip(
            ((i, j) for i in range(81) for j in range(i + 1, 81)), pair_dist
        )):
            p = cert_pairs[q]
            if (p["i"], p["j"]) != (i, j) or abs(p["distance_m"] - d) > 1e-7:
                raise AssertionError(f"{label}: pair certificate mismatch at {(i,j)}")

        aep = float(model.calcAEPcs3(
            x, freq, speeds, probs, direction, diameter, ci, co, rated, watts
        ).sum())
        expected = results["layouts"][label]
        if hashlib.sha256(raw).hexdigest() != expected["coordinates_sha256"]:
            raise AssertionError(f"{label}: coordinate hash mismatch")
        if abs(aep - expected["aep_mwh_per_year"]) > 1e-5:
            raise AssertionError(f"{label}: AEP mismatch {aep}")
        verified[label] = {
            "aep_mwh_per_year": aep,
            "delta_vs_published_debo_mwh": aep - debo_aep,
            "minimum_boundary_clearance_m": min_edge,
            "minimum_pair_spacing_m": min_spacing,
            "minimum_spacing_excess_over_396_m": min_spacing - 396,
            "physical_margin_checked_m": physical_margin,
            "all_81_points_in_inward_buffers": bool(in_buffer.all()),
            "point_clearances_certified": len(cert_points),
            "all_pair_distances_certified": len(cert_pairs),
            "coordinates_sha256": hashlib.sha256(raw).hexdigest(),
        }

    replay = {"DEBO_mwh_per_year": debo_aep, "layouts": verified}
    (HERE / "verification.json").write_text(json.dumps(replay, indent=2))
    print(json.dumps(replay, indent=2))


if __name__ == "__main__":
    main()
