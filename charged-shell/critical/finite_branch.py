"""Enclose one finite-amplitude Yukawa stationary shell and certify its chirality."""

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import json
import numpy as np
from flint import arb_mat
from prove import (
    B,
    basis,
    cross,
    dot,
    dyadic_matrix,
    geometry,
    radial,
    unit,
    verify_inertia,
)

HERE = Path(__file__).resolve().parent


def chart(points):
    frames = []
    for p in points:
        axis = min(range(3), key=lambda i: abs(float(p[i])))
        a = unit(cross(basis(axis), p))
        frames.append([a, cross(p, a)])
    spin = cross(points[0], points[1])
    fix = max(range(2), key=lambda j: abs(float(dot(spin, frames[1][j]))))
    assert abs(dot(spin, frames[1][fix])) > B(".1")
    keys = [
        (i, j)
        for i in range(32)
        for j in range(2)
        if (i, j) not in [(0, 0), (0, 1), (1, fix)]
    ]
    return frames, dict(zip(keys, range(61)))


def derivatives(points, frames, indices, width):
    t = width.union(-width)
    q = []
    J = []
    D = []
    for i, p in enumerate(points):
        w = [t if (i, h) in indices else B(0) for h in range(2)]
        norm = (1 + sum(z * z for z in w)).sqrt()
        u = [
            (p[k] + sum(w[h] * frames[i][h][k] for h in range(2))) / norm
            for k in range(3)
        ]
        q.append(u)
        uv = [dot(u, v) for v in frames[i]]
        jac = [
            [(v[k] - u[k] * uv[a]) / norm for k in range(3)]
            for a, v in enumerate(frames[i])
        ]
        J.append(jac)
        D.append(
            [
                [
                    [
                        -(
                            jac[a][k] * uv[b]
                            + jac[b][k] * uv[a]
                            + u[k] * dot(jac[a], frames[i][b])
                        )
                        / norm
                        for k in range(3)
                    ]
                    for b in range(2)
                ]
                for a in range(2)
            ]
        )
    H = arb_mat(61, 61)
    g = arb_mat(61, 1)
    E = B(0)
    for i, j in combinations(range(32), 2):
        r = (2 - 2 * dot(q[i], q[j])).sqrt()
        f = radial(r, B(42), "yukawa")
        E += f[0]
        keys = [(a, h) for a in (i, j) for h in range(2) if (a, h) in indices]
        for a, h in keys:
            other = j if a == i else i
            first = -2 * dot(J[a][h], q[other])
            g[indices[a, h], 0] += f[1] * first
            for b, k in keys:
                second_first = -2 * dot(J[b][k], q[j if b == i else i])
                second = -2 * (
                    dot(D[a][h][k], q[other]) if a == b else dot(J[a][h], J[b][k])
                )
                H[indices[a, h], indices[b, k]] += (
                    2 * f[2] * first * second_first + f[1] * second
                )
    return E, g, H, q


def chirality(q):
    # Compare unit-vector dot-product signatures, followed by the handedness of
    # any allowed images of a noncoplanar triple.
    dots = [[dot(a, b) for b in q] for a in q]
    low = [[a.lower() for a in row] for row in dots]
    high = [[a.upper() for a in row] for row in dots]

    # Integer enclosure bins avoid relying on a floating ordering for intervals.
    def floor_grid(x):
        return int((10**8 * x).floor().unique_fmpz())

    def ceil_grid(x):
        return int((10**8 * x).ceil().unique_fmpz())

    intervals = [
        list(
            zip(
                sorted(floor_grid(z) for z in lower),
                sorted(ceil_grid(z) for z in upper),
            )
        )
        for lower, upper in zip(low, high)
    ]
    tri = (0, 1, 4)
    possible = [
        [
            j
            for j, row in enumerate(intervals)
            if all(max(a, c) <= min(b, d) for (a, b), (c, d) in zip(intervals[i], row))
        ]
        for i in tri
    ]
    det = dot(q[tri[0]], cross(q[tri[1]], q[tri[2]]))
    images = []
    for target in product(*possible):
        if len(set(target)) != 3:
            continue
        if not all(
            dots[tri[a]][tri[b]].overlaps(dots[target[a]][target[b]])
            for a, b in combinations(range(3), 2)
        ):
            continue
        orientation = dot(q[target[0]], cross(q[target[1]], q[target[2]]))
        assert orientation * det > 0
        images.append(target)
    assert len(images) == 6 and tri in images
    print("All six possible images of the anchor triple preserve orientation.")


def main():
    raw = json.loads((HERE / "branches.json").read_text(), parse_float=str)
    assert raw["kappa"] == 42
    pts = [unit([B(x) for x in p]) for p in raw["relaxed"]]
    frames, indices = chart(pts)
    rad = B(Fraction(1, 2**31))
    _, g, H, _ = derivatives(pts, frames, indices, B(0))
    E, _, interval, q = derivatives(pts, frames, indices, rad)
    pin = next(h for h in range(2) if (1, h) not in indices)
    assert abs(dot(cross(q[0], q[1]), frames[1][pin])) > B(".1")
    P = dyadic_matrix(np.linalg.inv(np.array(H.tolist(), dtype=float)))
    C = arb_mat([[int(i == j) for j in range(61)] for i in range(61)]) - P * interval
    b = P * g
    contraction = max(sum(abs(C[i, j]) for j in range(61)).upper() for i in range(61))
    displacement = max(abs(b[i, 0]).upper() for i in range(61))
    assert contraction < B(".5") and displacement + contraction * rad < rad
    verify_inertia(
        interval,
        np.linalg.inv(np.linalg.cholesky(np.array(H.tolist(), dtype=float)).T),
        0,
    )
    geom = geometry()
    orig = sum(
        radial((2 - 2 * dot(geom[i], geom[j])).sqrt(), B(42), "yukawa")[0]
        for i, j in combinations(range(32), 2)
    )
    diff = (1 - E / orig) * 100

    assert diff > B(".1540") and diff < B(".1542")
    chirality(q)
    print(
        "Kappa 42: enclosed strict local minimum, energy gain between 0.1540% and 0.1542%, noncongruent mirror."
    )
    print(
        "Contraction bound:",
        contraction.str(6),
        "chart displacement:",
        displacement.str(6),
        "energy gain, %:",
        diff.str(6),
    )


if __name__ == "__main__":
    main()
