"""Exact stiffness enclosure for a vertex-mapped five-node pyramid (constant material)."""

from fractions import Fraction as Q
from itertools import product
import argparse
import json
from pathlib import Path

from flint import fmpq, fmpq_mat


CORNERS = [(-1, -1), (1, -1), (1, 1), (-1, 1)]
POWERS = list(product(range(2), repeat=2))


def cross(a, b):
    return [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def bilinear(values):
    return {
        (i, j): sum(u**i * v**j * w for (u, v), w in zip(CORNERS, values)) / 4
        for i, j in POWERS
    }


def geometry(vertices):
    if len(vertices) != 5 or any(len(p) != 3 for p in vertices):
        raise ValueError("Supply four cyclic base vertices followed by the apex.")
    xyz = [[Q(x) for x in p] for p in vertices]
    base = [[v - a for v, a in zip(p, xyz[-1])] for p in xyz[:4]]
    det = []
    nums = [[[] for _ in range(3)] for i in range(5)]
    for u, v in CORNERS:
        shape = [Q((1 + i * u) * (1 + j * v), 4) for i, j in CORNERS]
        du = [Q(i * (1 + j * v), 4) for i, j in CORNERS]
        dv = [Q(j * (1 + i * u), 4) for i, j in CORNERS]
        bu, bv, b = (
            [dot(weights, coord) for coord in zip(*base)] for weights in (du, dv, shape)
        )
        columns = [cross(bv, b), cross(b, bu), cross(bu, bv)]
        det.append(dot(bu, columns[0]))
        for i, d in enumerate(zip(du + [0], dv + [0], shape + [-1])):
            for j in range(3):
                nums[i][j].append(dot(d, [c[j] for c in columns]))
    sign = 1 if min(det) > 0 else -1 if max(det) < 0 else 0
    if sign == 0:
        raise ValueError("Jacobian vanishes or changes sign on the collapsed base.")
    den = bilinear([sign * v for v in det])
    top = [[bilinear([sign * v for v in coord]) for coord in row] for row in nums]
    mean = [[col[0, 0] / den[0, 0] for col in row] for row in top]
    # Use the null vector of the affine nodal fields to share one fluctuation
    # among all five shape gradients. The alternating minors are oriented volumes.
    affine = [p + [Q(1)] for p in xyz]
    eta = [
        (-1) ** i
        * rational(
            fmpq_mat(
                [[fq(x) for x in row] for j, row in enumerate(affine) if j != i]
            ).det()
        )
        for i in range(5)
    ]
    anchor = max(range(5), key=lambda i: abs(eta[i]))
    eta = [v / eta[anchor] for v in eta]
    fluct = [
        {s: top[anchor][k][s] - mean[anchor][k] * den[s] for s in POWERS}
        for k in range(3)
    ]
    assert all(
        top[i][k][s] - mean[i][k] * den[s] == eta[i] * fluct[k][s]
        for i in range(5)
        for k in range(3)
        for s in POWERS
    )
    return den, min(map(abs, det)), max(map(abs, det)), mean, eta, fluct


def fq(x):
    return fmpq(x.numerator, x.denominator)


def rational(x):
    return Q(int(x.p), int(x.q))


def moment(i, j):
    return Q(0) if i % 2 or j % 2 else Q(4, (i + 1) * (j + 1))


def integrate(poly, i=0, j=0):
    return sum(a * moment(i + x, j + y) for (x, y), a in poly.items())


def material_trace(tensor, material):
    return sum(tensor[i][j] * material[i][j] for i, j in product(range(3), repeat=2))


def bracket(vertices, n, material=None):
    """Return exact fractions. K = consistent + theta * direction * direction.T."""
    if n < 1:
        raise ValueError("Choose a positive Gauss order.")
    material = (
        [[Q(i == j) for j in range(3)] for i in range(3)]
        if material is None
        else [[Q(v) for v in row] for row in material]
    )
    if (
        len(material) != 3
        or any(len(row) != 3 for row in material)
        or any(material[i][j] != material[j][i] for i, j in product(range(3), repeat=2))
    ):
        raise ValueError("Supply a symmetric 3-by-3 material tensor.")
    for k in range(1, 4):
        if (
            fmpq_mat([[fq(material[i][j]) for j in range(k)] for i in range(k)]).det()
            <= 0
        ):
            raise ValueError("Material must be positive definite.")
    den, lo, hi, mean, eta, fluct = geometry(vertices)
    approx, lower, upper = cell_energy(den, lo, hi, fluct, n, material)
    vol = 4 * den[0, 0] / 3
    consistent = [
        [
            vol
            * sum(
                mean[i][a] * material[a][b] * mean[j][b]
                for a, b in product(range(3), repeat=2)
            )
            for j in range(5)
        ]
        for i in range(5)
    ]
    return dict(
        consistent=consistent,
        direction=eta,
        gauss=approx,
        lower=lower,
        upper=upper,
        volume=vol,
        det_range=(lo, hi),
    )


def cell_energy(den, lo, hi, fluct, n, material):
    powers = list(product(range(n), repeat=2))
    gram = fmpq_mat(
        [[fq(integrate(den, i + k, j + l)) for k, l in powers] for i, j in powers]
    )
    rhs = fmpq_mat([[fq(integrate(col, i, j)) for col in fluct] for i, j in powers])
    fit = gram.solve(rhs)
    energy = rhs.transpose() * fit
    residual = [dict(col) for col in fluct]
    for ix, (i, j) in enumerate(powers):
        for (a, b), coef in den.items():
            for k in range(3):
                t = (a + i, b + j)
                residual[k][t] = residual[k].get(t, 0) - coef * rational(fit[ix, k])
    sq = [
        [
            sum(
                va * vb * moment(i + a, j + b)
                for (i, j), va in pa.items()
                for (a, b), vb in pb.items()
            )
            for pb in residual
        ]
        for pa in residual
    ]
    approx = (
        material_trace(
            [[rational(energy[i, j]) for j in range(3)] for i in range(3)], material
        )
        / 3
    )
    remainder = material_trace(sq, material) / 3
    assert approx >= 0 and remainder >= 0
    return approx, approx + remainder / hi, approx + remainder / lo


def chebyshev_error(lo, hi, n):
    """Geometry-only relative error bound for the nonaffine energy."""
    if n == 1:
        return Q(1)
    if lo == hi:
        return Q(0)
    x = (hi + lo) / (hi - lo)
    prev, cur = Q(1), x
    for _ in range(2, n):
        prev, cur = cur, 2 * x * cur - prev
    return 1 / cur**2


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "vertices",
        type=Path,
        help="JSON with five xyz triples; rational strings are accepted.",
    )
    parser.add_argument("order", type=int)
    args = parser.parse_args()
    vertices = json.loads(args.vertices.read_text(), parse_float=str)
    r = bracket(vertices, args.order)
    print("Volume:", float(r["volume"]))
    print("Determinant range:", *[float(x) for x in r["det_range"]])
    print("Gauss coefficient of the rank-one term:", float(r["gauss"]))
    print("Enclosure from the residual:", float(r["lower"]), float(r["upper"]))
    print(
        "A priori relative hourglass error bound:",
        float(chebyshev_error(*r["det_range"], args.order)),
    )
