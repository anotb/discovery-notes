"""Poincare-map and finite field-line checks for four vacuum coil fields."""

import argparse
import json
import os
import sys
from math import cos, pi, sin, sqrt
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from numba import njit, prange, set_num_threads, get_num_threads
from scipy.optimize import brentq, root

ROOT = Path(__file__).resolve().parent
SRC = Path(os.environ.get("COIL_DATA_DIRECTORY", ROOT.parent))
sys.path.insert(0, str(SRC))
from coilphysics import (
    surface_at,
    coefficients,
    basis,
    transforms,
    expand,
    field,
    surface_grid,
)

CASE = json.loads((SRC / "case.json").read_text())
NF = CASE["boundary"]["n_field_periods"]
DESIGNS = ("reference", "candidate", "candidate-short", "trimmed")


def load_design(name):
    if name == "reference":
        return CASE["reference"]
    if name == "trimmed":
        trim = json.loads((ROOT / "trim.json").read_text())
        c = json.loads((SRC / trim["parent"]).read_text())
        relative = np.array(trim["relative_changes"])
        original = np.array(c["currents"])
        c["currents"] = ((1 + relative) * original).tolist()
        assert (
            np.max(abs(relative)) < 0.01
            and abs(np.linalg.norm(c["currents"]) / np.linalg.norm(original) - 1)
            < 1e-13
        )
        return c
    return json.loads((SRC / (name + ".json")).read_text())


def coils(name, nq, offset=0.0):
    c = load_design(name)
    co = coefficients(c)
    t = 2 * pi * (np.arange(nq) + offset) / nq
    tr, sg = transforms(NF)
    xt = expand(basis(co.shape[1] // 2, t) @ co, tr)
    vt = expand(basis(co.shape[1] // 2, t, 1) @ co, tr)
    vals = np.concatenate(
        (xt, vt * (np.kron(sg, c["currents"]) * 1e-7 * 2 * pi / nq)[:, None, None]),
        axis=-1,
    )
    return np.ascontiguousarray(vals.reshape(-1, 6).T)


@njit(cache=True, fastmath=True)
def rhs(R, Z, cs, sn, coil):
    px = R * cs
    py = R * sn
    bx = by = bz = 0.0
    for j in range(coil.shape[1]):
        x = px - coil[0, j]
        y = py - coil[1, j]
        z = Z - coil[2, j]
        d = x * x + y * y + z * z
        w = 1.0 / (d * sqrt(d))
        vx = coil[3, j]
        vy = coil[4, j]
        vz = coil[5, j]
        bx += w * (vy * z - vz * y)
        by += w * (vz * x - vx * z)
        bz += w * (vx * y - vy * x)
    fac = R / (by * cs - bx * sn)
    return fac * (bx * cs + by * sn), fac * bz


@njit(cache=True, nogil=True)
def path(r, z, co, parts, periods):
    h = 2 * pi / (NF * parts)
    tr = np.empty((periods * parts + 1, 2))
    tr[0] = r, z
    for i in range(periods * parts):
        ph = (i % parts) * h
        cs = cos(ph)
        sn = sin(ph)
        ch = cos(ph + h / 2)
        sh = sin(ph + h / 2)
        ce = cos(ph + h)
        se = sin(ph + h)
        a, b = rhs(r, z, cs, sn, co)
        c, d = rhs(r + a * h / 2, z + b * h / 2, ch, sh, co)
        e, f = rhs(r + c * h / 2, z + d * h / 2, ch, sh, co)
        g, k = rhs(r + e * h, z + f * h, ce, se, co)
        r += h * (a + 2 * c + 2 * e + g) / 6
        z += h * (b + 2 * d + 2 * f + k) / 6
        tr[i + 1] = r, z
        if not (0.25 < r < 2 and abs(z) < 1.0):
            tr[i + 1 :] = np.nan
            break
    return tr


def surface(parts, npol):
    ph = np.arange(parts) * 2 * pi / (NF * parts)
    theta = np.arange(npol) * 2 * pi / npol
    th, pp = np.meshgrid(theta, ph)
    xyz = surface_at(CASE["boundary"], th.ravel(), pp.ravel())[0].reshape(
        parts, npol, 3
    )
    return np.stack([np.linalg.norm(xyz[:, :, :2], axis=2), xyz[:, :, 2]], axis=-1)


def centroid(poly):
    x, y = poly.T
    x1, y1 = np.roll(poly, -1, axis=0).T
    a = x * y1 - x1 * y
    return np.array([np.sum((x + x1) * a), np.sum((y + y1) * a)]) / (3 * a.sum())


def radial(poly, center, ang):
    u = np.array([cos(ang), sin(ang)])
    normals = np.array([-u[1], u[0]])
    xy = poly - center
    y = xy @ normals
    xx = xy @ u
    jj = np.where((y > 0) != (np.roll(y, -1) > 0))[0]
    kk = (jj + 1) % len(y)
    dx = xx[jj] + y[jj] / (y[jj] - y[kk]) * (xx[kk] - xx[jj])
    good = dx[dx > 1e-10]
    return min(good)


@njit(cache=True)
def distances(tr, surf):
    worst = -1.0
    first = -1
    for i in range(len(tr)):
        p = surf[i % len(surf)]
        x, y = tr[i]
        if not np.isfinite(x):
            break
        ds = 1e9
        inside = False
        for j in range(len(p)):
            xx, yy = p[j]
            xx1, yy1 = p[(j + 1) % len(p)]
            dx = xx1 - xx
            dy = yy1 - yy
            if (yy > y) != (yy1 > y):
                if x < (xx1 - xx) * (y - yy) / (yy1 - yy) + xx:
                    inside = not inside
            t = max(
                0.0, min(1.0, ((x - xx) * dx + (y - yy) * dy) / (dx * dx + dy * dy))
            )
            ds = min(ds, (x - xx - t * dx) ** 2 + (y - yy - t * dy) ** 2)
        ds = sqrt(ds) * (-1 if inside else 1)
        if ds > 0.0 and first < 0:
            first = i
        worst = max(ds, worst)
        if worst >= 0.025:
            break
    return worst, first


@njit(cache=True, parallel=True)
def batch(seeds, co, parts, periods, surf):
    stats = np.empty((len(seeds), 2))
    section = np.empty((len(seeds), periods + 1, 2))
    for j in prange(len(seeds)):
        tr = path(seeds[j, 0], seeds[j, 1], co, parts, periods)
        stats[j, 0], stats[j, 1] = distances(tr, surf)
        section[j] = tr[::parts]
    return stats, section


def setup(name, nq, parts):
    co = coils(name, nq)
    sr = surface(parts, 384)
    cn = centroid(sr[0])
    assert NF == 3

    def resid(x):
        return path(*x, co, parts, 1)[-1] - x

    rx = brentq(
        lambda r: path(r, 0.0, co, parts, 1)[parts // 2, 1],
        cn[0] - radial(sr[0], cn, pi) * 0.97,
        cn[0] + radial(sr[0], cn, 0) * 0.97,
    )
    rr = root(resid, [rx, 0.0], tol=1e-10, options={"eps": 1e-12})
    assert np.linalg.norm(resid(rr.x)) < 1e-8
    axis = rr.x
    delta = 1e-5
    jac = np.array(
        [
            (resid(axis + v) - resid(axis - v)) / (2 * delta) + v / delta
            for v in delta * np.eye(2)
        ]
    ).T
    nu = np.arccos(np.trace(jac) / 2) * NF / (2 * pi)
    return co, sr, cn, axis, jac, nu


def residue(co, parts):
    # Both radial crossings of this orbit belong to the same four-cycle.
    r = brentq(lambda R: path(R, 0.0, co, parts, 2)[-1, 1], 0.982, 0.994)

    def four(x):
        return path(*x, co, parts, 4)[-1]

    # Reversibility makes (r,0) periodic in the continuum. Use the symmetric
    # point for the finite-step monodromy rather than Newton near a parabolic map.
    x = np.array([r, 0.0])
    tr = path(*x, co, parts, 4)
    eps = 1.0e-6
    jac = np.column_stack(
        [(four(x + d) - four(x - d)) / (2 * eps) for d in eps * np.eye(2)]
    )
    closure = np.linalg.norm(tr[-1] - x)
    assert closure < 2e-6 and abs(np.linalg.det(jac) - 1) < 2e-4
    return dict(
        outboard_R_m=r,
        residue=(2 - np.trace(jac)) / 4,
        closure_m=closure,
        monodromy_determinant=np.linalg.det(jac),
        other_intersection_R_m=tr[2 * parts, 0],
    )


def normal_error(name):
    data = load_design(name)
    surface, normal, area = surface_grid(CASE["boundary"], 260, 180)
    co = coils(name, 400)
    pos = np.ascontiguousarray(co[:3].T).reshape(30, 400, 3)
    tangent = np.ascontiguousarray(co[3:].T).reshape(30, 400, 3)
    b = field(surface, pos, tangent, np.ones(30))
    rel = (normal * b).sum(axis=1) / np.linalg.norm(b, axis=1)
    return dict(
        peak=float(max(abs(rel))), rms=float(sqrt(np.average(rel**2, weights=area)))
    )


def trace_case(name, nq, parts, turns, offsets):
    co, sr, cn, axis, jac, nu = setup(name, nq, parts)
    seeds = []
    for offset in offsets:
        for fraction in [0.8, 0.9, 0.95, 0.98]:
            for angle in (np.arange(8) + offset / 2) * pi / 4:
                v = np.array([cos(angle), sin(angle)])
                seeds.append(cn + fraction * radial(sr[0], cn, angle) * v)
    stats, sections = batch(np.array(seeds), co, parts, turns * NF, sr)
    # The 25 mm bucket includes farther excursions; a line is counted once.
    worst = np.minimum(stats[:, 0], 0.025)
    first = np.where(stats[:, 1] < 0, -1, stats[:, 1] / (parts * NF))
    assert np.isfinite(worst).all()
    return dict(
        axis_rz_m=axis.tolist(),
        axis_iota=nu,
        period_four=residue(co, parts),
        normal_error=normal_error(name),
        number_of_seeds=len(seeds),
        counts={
            str(mm): int((worst >= mm / 1000).sum()) for mm in (0, 0.1, 1, 5, 10, 25)
        },
        largest_capped_excursion_mm=float(max(worst) * 1000),
        excursions_capped_mm=(1000 * worst).tolist(),
        first_crossing_turn=first.tolist(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--nodes", type=int, default=128)
    p.add_argument("--steps", type=int, default=64, help="RK4 steps per field period")
    p.add_argument("--turns", type=int, default=64)
    p.add_argument("--designs", nargs="+", choices=DESIGNS, default=DESIGNS)
    p.add_argument("--rays", nargs="+", type=int, choices=[0, 1], default=[0, 1])
    p.add_argument("--output", type=Path)
    p.add_argument(
        "--check",
        action="store_true",
        help="Compare the 64-turn full seed grid with the frozen receipt",
    )
    a = p.parse_args()
    if a.nodes < 64 or a.steps < 32 or a.steps % 2 or a.turns < 1:
        p.error("Use >=64 nodes and an even number of steps >=32.")
    set_num_threads(min(6, get_num_threads()))
    rows = {}
    for name in a.designs:
        rows[name] = trace_case(name, a.nodes, a.steps, a.turns, a.rays)
        r = rows[name]
        print(
            name,
            "residue",
            r["period_four"]["residue"],
            "crossing counts",
            r["counts"],
            flush=True,
        )
    if a.check:
        if a.turns != 64 or a.rays != [0, 1] or a.nodes < 128 or a.steps < 64:
            p.error(
                "--check requires the full 64-turn grid with at least 128 nodes and 64 steps"
            )
        frozen = json.loads((ROOT / "results.json").read_text())["designs"]
        for name, row in rows.items():
            for threshold in ("5", "10", "25"):
                assert row["counts"][threshold] == frozen[name]["counts"][threshold]
            assert (
                abs(
                    row["period_four"]["residue"]
                    - frozen[name]["period_four"]["residue"]
                )
                < 3e-5
            )
            assert (
                abs(row["normal_error"]["peak"] - frozen[name]["normal_error"]["peak"])
                < 1e-8
            )
        print("Orbit, boundary field and finite-trace checks passed.")
    if a.output:
        a.output.write_text(
            json.dumps(
                dict(
                    nodes=a.nodes,
                    steps=a.steps,
                    turns=a.turns,
                    rays=a.rays,
                    designs=rows,
                ),
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )
