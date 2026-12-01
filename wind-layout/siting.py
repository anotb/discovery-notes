# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy", "shapely>=2", "pyyaml", "scipy"]
# ///
"""Recreate a matched siting-margin control for both layouts and use the upstream AEP solver."""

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


def guarded(layout, polygons, margin):
    zones = [
        next(k for k, p in enumerate(polygons) if p.covers(Point(x))) for x in layout
    ]
    inside = [p.buffer(-(margin + 0.02)) for p in polygons]
    y = layout.copy()
    for _ in range(200):
        for i, xy in enumerate(y):
            inner = inside[zones[i]]
            point = Point(xy)
            if not inner.covers(point):
                y[i] = inner.exterior.interpolate(inner.exterior.project(point)).coords[
                    0
                ]
        for i in range(len(y)):
            for j in range(i):
                delta = y[i] - y[j]
                dist = np.linalg.norm(delta)
                if dist < 396 + margin + 0.02:
                    move = delta * (396 + margin + 0.02 - dist) / dist / 2
                    y[i] += move
                    y[j] -= move
        points = [Point(xy) for xy in y]
        covered = all(polygons[k].covers(point) for point, k in zip(points, zones))
        clearance = min(
            polygons[k].boundary.distance(point) for point, k in zip(points, zones)
        )
        spacing = pdist(y).min()
        if covered and clearance >= margin and spacing >= 396 + margin:
            return y
    raise ValueError("Siting adjustment did not converge")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--margins", nargs="+", type=int, choices=(5, 10, 25), default=(5, 10, 25)
    )
    args = parser.parse_args()
    fetch(DEFAULT_CACHE)
    spec = importlib.util.spec_from_file_location(
        "provided_model", DEFAULT_CACHE / "provided_model.py"
    )
    model = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(model)
    direction, freq, speeds, probs, *_ = model.getWindRoseYAML(
        DEFAULT_CACHE / "iea37-windrose-cs4.yaml"
    )
    ci, co, rated, power, diam = model.getTurbAtrbtYAML(
        DEFAULT_CACHE / "iea37-10mw.yaml"
    )
    bounds = yaml.safe_load((DEFAULT_CACHE / "iea37-boundary-cs4.yaml").read_text())[
        "boundaries"
    ]
    polygons = [Polygon(vertices) for vertices in bounds.values()]
    records = json.loads((HERE / "siting-control.json").read_text())
    for margin in args.margins:
        total = {}
        for label, path in (
            ("DEBO", DEFAULT_CACHE / "debo.yaml"),
            ("challenger", HERE / "layout.yaml"),
        ):
            original = model.getTurbLocYAML(path)[0]
            adjusted = guarded(original, polygons, margin)
            saved = records[str(margin)][label]
            np.testing.assert_allclose(adjusted, saved["coords"], atol=1e-4, rtol=0)
            mwh = model.calcAEPcs3(
                adjusted, freq, speeds, probs, direction, diam, ci, co, rated, power
            ).sum()
            np.testing.assert_allclose(mwh, saved["aep_mwh"], atol=1e-3, rtol=0)
            total[label] = float(mwh)
        print(
            f"{margin} m paired margin: {total['challenger'] - total['DEBO']:.3f} MWh/year gained",
            flush=True,
        )


if __name__ == "__main__":
    main()
