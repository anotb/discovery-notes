# /// script
# requires-python = "==3.12.*"
# dependencies = ["numpy==2.5.5", "numba==0.68.1", "pyyaml==6.0.4"]
# ///
"""Replay the interpolated 36,000-bearing numerical test in a compiled Gaussian wake model."""

import os

os.environ["NUMBA_NUM_THREADS"] = "3"
import json
import importlib.util
from pathlib import Path
import sys

import numpy as np
from numba import njit, prange

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from upstream import DEFAULT_CACHE, fetch


@njit(parallel=True, cache=True)
def powers(x, angles, ws, coef=0.0324555):
    """Per-direction, per-speed AEP if that wind vector were present all year (MWh/year)."""
    ret = np.zeros((len(angles), len(ws)))
    for t in prange(len(angles)):
        a = np.pi * (270.0 - angles[t]) / 180
        c = np.cos(a)
        s = np.sin(a)
        for i in range(len(x)):
            v2 = 0.0
            for j in range(len(x)):
                dx = x[i, 0] - x[j, 0]
                dy = x[i, 1] - x[j, 1]
                down = c * dx + s * dy
                cross = -s * dx + c * dy
                if down > 0:
                    sigma = 198.0 / np.sqrt(8) + coef * down
                    deficit = 1.0 - np.sqrt(
                        1.0 - (8.0 / 9.0) * 198.0**2 / (8.0 * sigma**2)
                    )
                    v2 += deficit**2 * np.exp(-((cross / sigma) ** 2))
            speedfactor = 1.0 - np.sqrt(v2)
            for b in range(len(ws)):
                effective = ws[b] * speedfactor
                if 4 <= effective < 11:
                    ret[t, b] += 87600.0 * ((effective - 4) / 7) ** 3
                elif 11 <= effective < 25:
                    ret[t, b] += 87600.0
    return ret


def main():
    fetch(DEFAULT_CACHE)
    spec = importlib.util.spec_from_file_location(
        "provided_model", DEFAULT_CACHE / "provided_model.py"
    )
    original = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(original)
    parent = original.getTurbLocYAML(DEFAULT_CACHE / "debo.yaml")[0]
    candidate = np.array(json.loads((HERE / "coordinates.json").read_text()))
    _, _, speeds, conditional, *_ = original.getWindRoseYAML(
        DEFAULT_CACHE / "iea37-windrose-cs4.yaml"
    )
    angles = np.arange(36000) / 100.0
    index = angles.astype(int)
    fraction = (angles - index)[:, None]
    laws = (1 - fraction) * conditional[index] + fraction * conditional[
        (index + 1) % 360
    ]
    gains = (
        (powers(candidate, angles, speeds) - powers(parent, angles, speeds)) * laws
    ).sum(axis=1)
    info = json.loads((HERE / "offgrid.json").read_text())
    if int(np.sum(gains > 1e-6)) != info["n_positive"]:
        raise ValueError("Positive direction count differs")
    negative = np.column_stack((angles[gains < 0], gains[gains < 0]))
    np.testing.assert_allclose(
        negative, np.asarray(info["negative_examples"]), atol=2e-5, rtol=0
    )
    print(
        f"{np.sum(gains > 1e-6)}/{len(gains)} positive bearings. Losses (degrees, conditional MWh/year): {negative.tolist()}"
    )


if __name__ == "__main__":
    main()
