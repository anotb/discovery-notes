"""Polish the published DEBO layout with exact all-direction wake derivatives."""

import argparse
import json
import os
from pathlib import Path
import time

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "3"
import numpy as np
from numba import njit, prange
from scipy.optimize import minimize, LinearConstraint
from scipy.spatial.distance import pdist
from shapely import constrained_delaunay_triangles
from shapely.geometry import Polygon, Point
import yaml
import provided_model as reference

ROOT = Path(__file__).resolve().parent
DEBO = reference.getTurbLocYAML(ROOT / "debo.yaml")[0]
DIR, FREQ, WS, PROB, *_ = reference.getWindRoseYAML(ROOT / "iea37-windrose-cs4.yaml")
CI, CO, RATED, POWER, DIAM = reference.getTurbAtrbtYAML(ROOT / "iea37-10mw.yaml")
ANGLES = np.deg2rad(270.0 - DIR)
ROSE = PROB * FREQ[:, None]
POLYS = [
    Polygon(r)
    for r in yaml.safe_load((ROOT / "iea37-boundary-cs4.yaml").read_text())[
        "boundaries"
    ].values()
]
TRIANGLES = [v for poly in POLYS for v in constrained_delaunay_triangles(poly).geoms]


@njit(parallel=True, cache=True)
def raw(x, theta, rose, ws, diam, ci, co, rated, power):
    n = x.shape[0]
    nd = len(theta)
    energy = np.zeros(nd)
    grad = np.zeros((nd, n, 2))
    k = 0.0324555
    constant = (8.0 / 9.0) * diam**2 / 8.0
    for t in prange(nd):
        c = np.cos(theta[t])
        s = np.sin(theta[t])
        dxgrad = np.zeros(n)
        dygrad = np.zeros(n)
        for i in range(n):
            loss_square = 0.0
            for j in range(n):
                dx = x[i, 0] - x[j, 0]
                dy = x[i, 1] - x[j, 1]
                u = c * dx + s * dy
                v = -s * dx + c * dy
                if u <= 0:
                    dxgrad[j] = 0.0
                    dygrad[j] = 0.0
                    continue
                sigma = k * u + diam / np.sqrt(8.0)
                q = constant / sigma**2
                h = np.sqrt(1 - q)
                exp = np.exp(-((v / sigma) ** 2))
                square = (1 - h) ** 2 * exp
                loss_square += square
                du = (
                    2 * (1 - h) * (-q * k / (h * sigma)) * exp
                    + square * 2 * (v / sigma) ** 2 * k / sigma
                )
                dv = -2 * v / sigma**2 * square
                dxgrad[j] = du * c - dv * s
                dygrad[j] = du * s + dv * c
            loss = np.sqrt(loss_square)
            dp = 0.0
            for t2 in range(len(ws)):
                eff = ws[t2] * (1 - loss)
                b = rose[t, t2] * power * (8760.0 / 1.0e9)
                if ci <= eff < rated:
                    f = (eff - ci) / (rated - ci)
                    energy[t] += b * f * f * f
                    dp -= 3 * b * f * f * ws[t2] / (rated - ci)
                elif rated <= eff < co:
                    energy[t] += b
            if loss > 0:
                factor = dp / (2 * loss)
                for j in range(n):
                    gx = factor * dxgrad[j]
                    gy = factor * dygrad[j]
                    grad[t, i, 0] += gx
                    grad[t, j, 0] -= gx
                    grad[t, i, 1] += gy
                    grad[t, j, 1] -= gy
    return energy, grad.sum(axis=0)


def score(x):
    e, g = raw(np.ascontiguousarray(x), ANGLES, ROSE, WS, DIAM, CI, CO, RATED, POWER)
    return e.sum(), g


def triangle_constraints(x):
    a = []
    b = []
    for i, xy in enumerate(x):
        point = Point(xy)
        triangle = min(TRIANGLES, key=lambda poly: poly.distance(point))
        pts = np.asarray(triangle.exterior.coords)[:-1]
        center = pts.mean(0)
        for start, end in zip(pts, np.roll(pts, -1, axis=0)):
            edge = end - start
            normal = np.array([-edge[1], edge[0]]) / np.linalg.norm(edge)
            if normal @ (center - start) < 0:
                normal *= -1
            row = np.zeros(x.shape)
            row[i] = normal
            a.append(row.ravel())
            b.append((normal @ (start - xy) + 0.015) / 100)
    return LinearConstraint(np.array(a), np.array(b), np.inf)


def polish(x, start_delta=None, maxiter=220, range_m=225):
    n = len(x)
    a, b = np.triu_indices(n, 1)
    active = np.linalg.norm(x[a] - x[b], axis=1) < (
        2 * DIAM + 2 * np.sqrt(2) * range_m + 1.0
    )
    a, b = a[active], b[active]

    def pairdelta(v):
        y = x + 100.0 * v.reshape(-1, 2)
        return (y[a] - y[b]) / 100.0

    def fun(v):
        return (pairdelta(v) ** 2).sum(1) - ((2 * DIAM + 0.015) / 100) ** 2

    def jac(v):
        u = 2 * pairdelta(v)
        z = np.zeros((len(a), n, 2))
        idx = np.arange(len(a))
        z[idx, a] = u
        z[idx, b] = -u
        return z.reshape(len(a), -1)

    def obj(v):
        e, g = score(x + 100 * v.reshape(-1, 2))
        return -e, (-100 * g).ravel()

    v = np.zeros_like(x) if start_delta is None else start_delta / 100
    opt = minimize(
        obj,
        v.ravel(),
        jac=True,
        method="SLSQP",
        bounds=[(-range_m / 100, range_m / 100)] * x.size,
        constraints=[triangle_constraints(x), {"type": "ineq", "fun": fun, "jac": jac}],
        options={"maxiter": maxiter, "ftol": 1e-9},
    )
    return x + 100 * opt.x.reshape(-1, 2), opt


def checks(x):
    distances = [min(poly.distance(Point(xy)) for poly in POLYS) for xy in x]
    return {
        "num_turbines": len(x),
        "min_spacing_m": float(pdist(x).min()),
        "max_outside_m": max(distances),
        "all_points_covered": all(any(p.covers(Point(xy)) for p in POLYS) for xy in x),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--input", type=Path)
    cli.add_argument("--name", default="polish")
    cli.add_argument("--iter", type=int, default=220)
    args = cli.parse_args()
    x = DEBO if args.input is None else np.array(json.loads(args.input.read_text()))
    tic = time.monotonic()
    e, g = score(x)
    # Directional derivative control away from exact equality boundaries.
    perturb = np.random.default_rng(121).normal(size=x.shape)
    h = 0.001
    fd = (score(x + h * perturb)[0] - score(x - h * perturb)[0]) / (2 * h)
    print(
        "initial",
        e,
        "GWh, derivative analytic / finite",
        float((g * perturb).sum()),
        fd,
        "checks",
        checks(x),
        flush=True,
    )
    y, o = polish(x, maxiter=args.iter)
    (ROOT / f"{args.name}.json").write_text(json.dumps(y.tolist(), indent=1))
    report = {
        "initial_gwh": e,
        "final_gwh": score(y)[0],
        "checks": checks(y),
        "iterations": o.nit,
        "status": o.message,
        "elapsed_s": time.monotonic() - tic,
    }
    print(report, flush=True)
    (ROOT / f"{args.name}-result.json").write_text(json.dumps(report, indent=2))
