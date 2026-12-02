"""Follow the frozen 98%-radius +R launch independently for 64 complete toroidal turns."""

from pathlib import Path
import argparse, json, math
import numpy as np
from numba import njit
from scipy.integrate import solve_ivp
from check import current_segments
from peak import field


def surfaces(boundary, phases, ntheta):
    rc = np.asarray(boundary["r_cos"])
    zs = np.asarray(boundary["z_sin"])
    theta = 2 * np.pi * np.arange(ntheta) / ntheta
    polys = []
    for p in phases:
        r = np.zeros(ntheta)
        z = np.zeros(ntheta)
        for m, n in np.ndindex(rc.shape):
            ang = m * theta - (n - (rc.shape[1] // 2)) * 3 * p
            r += rc[m, n] * np.cos(ang)
            z += zs[m, n] * np.sin(ang)
        polys.append(np.column_stack([r, z]))
    return np.array(polys)


def seed_r(boundary):
    poly = surfaces(boundary, [0.0], 384)[0]
    r, z = poly.T
    r1, z1 = np.roll(r, -1), np.roll(z, -1)
    wedge = r * z1 - r1 * z
    centroid = np.sum((r + r1) * wedge) / (3 * np.sum(wedge))
    assert abs(np.sum((z1 + z) * wedge) / (3 * np.sum(wedge))) < 1e-12
    ii = np.flatnonzero((z1 > 0) != (z > 0))
    rim = min(
        v for v in (r[ii] - z[ii] * (r1[ii] - r[ii]) / (z1[ii] - z[ii])) if v > centroid
    )
    return centroid + 0.98 * (rim - centroid)


@njit(cache=True, nogil=True)
def rhs(ph, y, low, high):
    # Correct the leading second-order polygon discretization in B before integrating.
    a, b, c = field(low, ph, y[0], y[1])
    x, yphi, z = field(high, ph, y[0], y[1])
    return np.array(
        [y[0] * (4 * x - a) / (4 * yphi - b), y[0] * (4 * z - c) / (4 * yphi - b)]
    )


@njit(cache=True, nogil=True)
def signed_distances(tr, poly):
    out = np.empty(len(tr))
    for i in range(len(tr)):
        x, z = tr[i]
        p = poly[i % len(poly)]
        crossed = 0
        d2 = 1.0e10
        for j in range(len(p)):
            a, b = p[j - 1, 0], p[j - 1, 1]
            c, d = p[j, 0], p[j, 1]
            dr, dz = c - a, d - b
            s = min(1.0, max(0.0, ((x - a) * dr + (z - b) * dz) / (dr * dr + dz * dz)))
            d2 = min(d2, (x - a - s * dr) ** 2 + (z - b - s * dz) ** 2)
            if (b < z) != (d < z) and x < a + (z - b) * dr / dz:
                crossed += 1
        out[i] = math.sqrt(d2) * (-1 if crossed % 2 else 1)
    return out


def check(curves, b, panels, nt=192, turns=64):
    lo = current_segments(curves, panels // 2)
    hi = current_segments(curves, panels)
    initial = seed_r(b)
    end = 2 * np.pi * turns
    samples = np.linspace(0, end, turns * 3 * nt + 1)
    sol = solve_ivp(
        rhs,
        (0.0, end),
        [initial, 0.0],
        args=(lo, hi),
        method="DOP853",
        rtol=1e-10,
        atol=1e-12,
        t_eval=samples,
    )
    assert sol.success
    polygon = surfaces(b, samples[:nt], 768)
    d = signed_distances(sol.y.T, polygon)
    first = np.flatnonzero(d > 0)
    return dict(
        seed=initial,
        panels=panels,
        turns=turns,
        period_samples=nt,
        boundary_poloidal_samples=768,
        maximum_outside_m=float(np.max(d)),
        maximum_at_turn=float(samples[np.argmax(d)] / (2 * np.pi)),
        first_positive_turn=float(samples[first[0]] / (2 * np.pi))
        if len(first)
        else None,
        over5mm=bool(np.max(d) > 0.005),
    )


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("directory", type=Path)
    a.add_argument("--panels", default=256, type=int)
    a.add_argument("--trim", type=Path)
    a.add_argument("--output", type=Path)
    args = a.parse_args()
    case = json.loads((args.directory / "case.json").read_text())
    coil = json.loads((args.directory / "candidate-short.json").read_text())
    if args.trim:
        changes = json.loads(args.trim.read_text())
        if isinstance(changes, dict):
            changes = changes["relative_changes"]
        coil["currents"] = (
            np.array(coil["currents"]) * (1 + np.array(changes))
        ).tolist()
    out = check(coil, case["boundary"], args.panels)
    print(json.dumps(out))
    if args.output:
        args.output.write_text(json.dumps(out, indent=2) + "\n")
