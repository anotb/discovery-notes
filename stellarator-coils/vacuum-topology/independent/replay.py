"""Recreate the independent periodic-orbit, boundary-field and field-line checks."""

import argparse
import json
from pathlib import Path

import numpy as np
from numba import get_num_threads, set_num_threads

from check import audit, current_segments, field_jet
from peak import field, measure
from seed import check as launch

HERE = Path(__file__).resolve().parent


def controls(design):
    t = 2 * np.pi * np.arange(512) / 512
    points = np.array([np.cos(t), np.sin(t), np.zeros_like(t)]).T
    segments = np.column_stack(
        [points, np.roll(points, -1, axis=0) - points, np.full(512, 0.1)]
    )
    for z in [0.2, 0.65]:
        got = field(segments, 0.0, 0.0, z)
        target = 0.2 * np.pi / (1 + z * z) ** 1.5
        assert abs(got[0]) + abs(got[1]) < 1e-12
        assert abs(got[2] / target - 1) < 3e-5
    seg = current_segments(design, 128)
    maximum = 0.0
    for angle, x in [(0.0, [0.92, 0.011]), (0.37, [1.02, -0.12]), (0.68, [0.87, 0.03])]:

        def o(rhs):
            a, b, c = field(seg, angle, *rhs)
            return rhs[0] * np.array([a, c]) / b

        delta = 2e-6
        num = np.column_stack(
            [(o(x + v) - o(x - v)) / (2 * delta) for v in delta * np.eye(2)]
        )
        analytic = np.array(field_jet(seg, angle, *x)[2:]).reshape(2, 2)
        maximum = max(maximum, float(np.max(abs(num - analytic))))
    assert maximum < 1e-7
    return maximum


def run(source, multiplier_path, quick):
    case = json.loads((source / "case.json").read_text())
    designs = {"reference": case["reference"]}
    for name in ["candidate", "candidate-short"]:
        designs[name] = json.loads((source / (name + ".json")).read_text())
    changes = np.array(json.loads(multiplier_path.read_text())["relative_changes"])
    currents = np.array(designs["candidate-short"]["currents"])
    new_current = currents * (1 + changes)
    assert np.max(abs(changes)) < 0.01
    assert abs(np.linalg.norm(new_current) / np.linalg.norm(currents) - 1) < 1e-12
    designs["trim"] = dict(designs["candidate-short"], currents=new_current)
    result = {"max_derivative_error": controls(designs["reference"]), "orbits": {}}
    for (name, data), target in zip(
        designs.items(), [-0.13257334, -0.10716657, -0.03842671, -0.00026130]
    ):
        rows = [
            audit(data, n, 5e-10, [0.91575, 0])
            for n in ([256, 512] if quick else [512, 1024, 2048])
        ]
        extrap = (4 * rows[-1]["residue"] - rows[-2]["residue"]) / 3
        assert all(
            abs(row["iota_geometric_RZ"] - 0.75) < 1e-7 and row["residue"] < 0
            for row in rows
        )
        assert abs(extrap - target) < (3e-5 if quick else 2e-6)
        result["orbits"][name] = {"runs": rows, "residue_extrapolation": extrap}
        print(name, extrap, flush=True)
    max_peaks, area_rms = {}, {}
    for name in ["reference", "trim"]:
        rows = [
            measure(designs[name], case["boundary"], n)
            for n in ([256] if quick else [512, 1024])
        ]
        max_peaks[name] = rows[-1]["refined_peak"][0]
        area_rms[name] = rows[-1]["area_rms"]
        result.setdefault("peak_search", {})[name] = rows
    assert max_peaks["trim"] < 0.0081 and max_peaks["reference"] > 0.0094
    assert area_rms["trim"] > area_rms["reference"]
    for name in ("candidate-short", "trim"):
        result.setdefault("seed_98_fraction", {})[name] = launch(
            designs[name], case["boundary"], 128 if quick else 256
        )
    assert (
        0.0006
        < result["seed_98_fraction"]["candidate-short"]["maximum_outside_m"]
        < 0.00095
    )
    assert 0.0108 < result["seed_98_fraction"]["trim"]["maximum_outside_m"] < 0.0115
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to check the numerical controls.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coils", type=Path, default=HERE.parent.parent)
    parser.add_argument("--trim", type=Path, default=HERE.parent / "trim.json")
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    set_num_threads(min(2, get_num_threads()))
    summary = run(args.coils, args.trim, args.quick)
    if args.output:
        args.output.write_text(json.dumps(summary, indent=2) + "\n")
