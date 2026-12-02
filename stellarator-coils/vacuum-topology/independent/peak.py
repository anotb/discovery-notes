"""Independent peak search for boundary-normal field of the current-only control."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from numba import get_num_threads, njit, prange, set_num_threads
from scipy.optimize import minimize
from scipy.ndimage import maximum_filter

from check import current_segments


def surface(b, t, ph):
    rc, zs = np.array(b["r_cos"]), np.array(b["z_sin"])
    m, n = np.indices(rc.shape)
    m = m.ravel()
    n = (n.ravel() - (rc.shape[1] // 2)) * b["n_field_periods"]
    angle = t[:, None] * m - ph[:, None] * n
    c, s = np.cos(angle), np.sin(angle)
    r = c @ rc.ravel()
    z = s @ zs.ravel()
    rt = -s @ (m * rc.ravel())
    zt = c @ (m * zs.ravel())
    rp = s @ (n * rc.ravel())
    zp = -c @ (n * zs.ravel())
    normal = np.column_stack([-r * zt, zt * rp - rt * zp, r * rt])
    area = np.linalg.norm(normal, axis=1)
    return r, z, normal / area[:, None], area


@njit(cache=True, nogil=True, fastmath=True)
def field(segments, phi, r, z):
    c, s = math.cos(phi), math.sin(phi)
    bx = by = bz = 0.0
    for k in range(len(segments)):
        ux = r * c - segments[k, 0]
        uy = r * s - segments[k, 1]
        uz = z - segments[k, 2]
        dx, dy, dz = segments[k, 3], segments[k, 4], segments[k, 5]
        vx, vy, vz = ux - dx, uy - dy, uz - dz
        a = math.sqrt(ux * ux + uy * uy + uz * uz)
        b = math.sqrt(vx * vx + vy * vy + vz * vz)
        f = segments[k, 6] * (1 / a + 1 / b) / (a * b + ux * vx + uy * vy + uz * vz)
        bx += f * (dy * uz - dz * uy)
        by += f * (dz * ux - dx * uz)
        bz += f * (dx * uy - dy * ux)
    return bx * c + by * s, by * c - bx * s, bz


@njit(cache=True, parallel=True)
def ratio(seg, ph, r, z, normal):
    out = np.empty_like(ph)
    for j in prange(len(ph)):
        a, b, c = field(seg, ph[j], r[j], z[j])
        out[j] = (normal[j, 0] * a + normal[j, 1] * b + normal[j, 2] * c) / math.sqrt(
            a * a + b * b + c * c
        )
    return out


def measure(curves, b, panels, nt=180, np_=96):
    seg = current_segments(curves, panels)
    ts = (np.arange(nt) + 0.37) * 2 * np.pi / nt
    ps = (np.arange(np_) + 0.29) * 2 * np.pi / (3 * np_)
    t, p = np.meshgrid(ts, ps)
    t = t.ravel()
    p = p.ravel()
    r, z, n, area = surface(b, t, p)
    values = ratio(seg, p, r, z, n)
    peaks = np.abs(values).reshape(np_, nt)
    mask = (maximum_filter(peaks, size=3, mode="wrap") == peaks) & (
        peaks > 0.9 * peaks.max()
    )
    candidates = []

    def objective(x):
        ph = np.array([x[1]])
        rr, zz, nn, _ = surface(b, np.array([x[0]]), ph)
        v = np.array(field(seg, ph[0], rr[0], zz[0]))
        return -abs(nn[0] @ v) / np.linalg.norm(v)

    for i in np.flatnonzero(mask):
        loc = minimize(
            objective,
            [t[i], p[i]],
            method="Nelder-Mead",
            options={"xatol": 1e-10, "fatol": 2e-15, "maxiter": 250},
        )
        candidates.append([-float(loc.fun), *map(float, loc.x)])
    return dict(
        panels=panels,
        mesh=[nt, np_],
        sample_peak=float(np.max(peaks)),
        refined_peak=max(candidates),
        num_refined=len(candidates),
        area_rms=float(np.sqrt(np.average(values**2, weights=area))),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("design")
    parser.add_argument("--trim", type=Path)
    parser.add_argument("--panels", type=int, default=512)
    parser.add_argument("--output", type=Path)
    a = parser.parse_args()
    set_num_threads(min(3, get_num_threads()))
    case = json.loads((a.directory / "case.json").read_text())
    curves = (
        case["reference"]
        if a.design == "reference"
        else json.loads((a.directory / (a.design + ".json")).read_text())
    )
    if a.trim:
        curves["currents"] = (
            np.array(curves["currents"])
            * (1 + np.array(json.loads(a.trim.read_text())["relative_changes"]))
        ).tolist()
    result = measure(curves, case["boundary"], a.panels)
    print(result)
    if a.output:
        a.output.write_text(json.dumps(result, indent=2) + "\n")
