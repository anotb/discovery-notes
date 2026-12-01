# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy", "PyYAML==6.0.3", "python-flint==0.9.0"]
# ///
"""Run the original 360-bin evaluator and check all candidate siting constraints exactly."""

import hashlib
import argparse
import importlib.util
import json
import math
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from urllib.request import urlopen
from tempfile import TemporaryDirectory

from prepare import ARCHIVE, HERE, load


def geometry(points):
    raw = load(
        ARCHIVE / "iea37-boundary-cs4.yaml",
        "3e7cbe4701395feadb0d03538403168606ffb0077ae905c195c79e5ba7d2b038",
        "yaml",
    )["boundaries"]
    rings = {k: [(F(x), F(y)) for x, y in r] for k, r in raw.items()}
    sites = Counter()
    margin = None
    for x, y in points:
        owners = []
        for k, ring in rings.items():
            winding = 0
            nearest = None
            for (ax, ay), (bx, by) in zip(ring, ring[1:] + ring[:1]):
                dx, dy = bx - ax, by - ay
                size = dx**2 + dy**2
                if size == 0:
                    continue
                cross = dx * (y - ay) - dy * (x - ax)
                if ay <= y < by and cross > 0:
                    winding += 1
                if by <= y < ay and cross < 0:
                    winding -= 1
                p = max(0, min(1, ((x - ax) * dx + (y - ay) * dy) / size))
                d = (x - ax - p * dx) ** 2 + (y - ay - p * dy) ** 2
                nearest = d if nearest is None else min(d, nearest)
            if winding:
                owners.append(k)
                margin = nearest if margin is None else min(margin, nearest)
        assert len(owners) == 1
        sites[owners[0]] += 1
    min_sq = min(
        (a - c) ** 2 + (b - d) ** 2 for (a, b), (c, d) in combinations(points, 2)
    )
    assert (
        sites == {"IIIa": 30, "IIIb": 10, "IVa": 15, "IVb": 13, "IVc": 13}
        and margin > 0
        and min_sq >= 396**2
    )
    return {
        "sites": dict(sites),
        "minimum_spacing_m": math.sqrt(min_sq),
        "minimum_boundary_distance_m": math.sqrt(margin),
    }


def main(fn):
    import numpy as np

    assert (
        hashlib.sha256(fn.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
        == "0070928822b12aac25459c5ede8189f0e5e497f281c351c0d3b9eda4d656fbc4"
    )
    spec = importlib.util.spec_from_file_location("original", fn)
    original = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(original)
    data = load(
        HERE / "coordinates.json",
        "6ee01842d51ebeaab3ad8de593e32059badb8ced2a506063f7d4a91210f9f6c7",
        "json",
    )
    dirs, freq, speed, p, *_ = original.getWindRoseYAML(
        ARCHIVE / "iea37-windrose-cs4.yaml"
    )
    ci, co, rated, power, diam = original.getTurbAtrbtYAML(ARCHIVE / "iea37-10mw.yaml")
    energies = []
    for layout in (
        original.getTurbLocYAML(ARCHIVE / "debo.yaml")[0],
        np.asarray(data, dtype=float),
    ):
        energies.append(
            original.calcAEPcs3(
                layout, freq, speed, p, dirs, diam, ci, co, rated, power
            )
        )
    ref, test = energies
    assert np.all(test > ref) and abs(sum(test - ref) - 34.4249288) < 1e-6
    g = geometry([tuple(map(F, row)) for row in data])
    document = {
        "original_DEBO_MWh_per_year": float(sum(ref)),
        "candidate_MWh_per_year": float(sum(test)),
        "gain_MWh_per_year": float(sum(test - ref)),
        "gain_positive_at_archived_bearings": int(np.count_nonzero(test > ref)),
        "geometry": g,
    }
    return document


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--original-model",
        type=Path,
        help="Path to the unchanged archived provided_model.py",
    )
    group.add_argument(
        "--fetch-original",
        action="store_true",
        help="Download the pinned evaluator into temporary storage",
    )
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        fn = args.original_model
        if args.fetch_original:
            fn = Path(tmp) / "provided_model.py"
            url = "https://raw.githubusercontent.com/jaredthomas68/thomas2022-8-opt-algs-wflop/41d7290b8cc9bf3d90b25d844312f4790037806d/src/physics-models/provided_model.py"
            with urlopen(url, timeout=30) as resp:
                fn.write_bytes(resp.read())
        import sys

        sys.dont_write_bytecode = True
        print(json.dumps(main(fn), indent=2))
