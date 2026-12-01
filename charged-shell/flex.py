"""Exact tangent flexes of the 60 shortest bonds, in the ring Z[phi]."""

from fractions import Fraction as F
from itertools import combinations, product
from flint import fmpq_mat
import json
from pathlib import Path
import numpy as np
from certify import geometry, B, cross, dot, basis, unit

HERE = Path(__file__).resolve().parent


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def mul(a, b):
    return (a[0] * b[0] + a[1] * b[1], a[0] * b[1] + a[1] * b[0] + a[1] * b[1])


def dp(a, b):
    z = (0, 0)
    for x, y in zip(a, b):
        z = add(z, mul(x, y))
    return z


def cp(a, b):
    return [
        sub(mul(a[(j + 1) % 3], b[(j + 2) % 3]), mul(a[(j + 2) % 3], b[(j + 1) % 3]))
        for j in range(3)
    ]


def equations():
    p = geometry()
    raw = []
    for k in range(3):
        for a, b in product((-1, 1), repeat=2):
            q = [(0, 0), (a, 0), (0, b)]
            raw.append(q[k:] + q[:k])
    near = lambda i, j: dot(p[i], p[j]) > B(".44")
    tris = [
        q
        for q in combinations(range(12), 3)
        if all(near(*e) for e in combinations(q, 2))
    ]
    for i, j, k in tris:
        raw.append([add(add(raw[i][d], raw[j][d]), raw[k][d]) for d in range(3)])
    bonds = [(i, 12 + j) for j, tr in enumerate(tris) for i in tr]
    assert len(bonds) == 60
    assert len({dp(raw[i], raw[j]) for i, j in bonds}) == 1
    assert len({dp(q, q) for q in raw[:12]}) == len({dp(q, q) for q in raw[12:]}) == 1
    bondset = set(bonds)
    for i, j in combinations(range(32), 2):
        delta = [a - b for a, b in zip(p[i], p[j])]
        rr = dot(delta, delta)
        assert rr < B(".45") if (i, j) in bondset else rr > B(".50")
    axes = [min(range(3), key=lambda j: abs(float(r[j]))) for r in p]
    aa = unit(cross(basis(axes[1]), p[1]))
    rot = cross(p[0], p[1])
    gauge = 2 + max(
        range(2), key=lambda j: abs(float(dot(rot, [aa, cross(p[1], aa)][j])))
    )
    ids = [k for k in range(64) if k not in (0, 1, gauge)]
    tangents = []
    scales = []
    for j, q in enumerate(raw):
        axis = [(int(s == axes[j]), 0) for s in range(3)]
        a = cp(axis, q)
        tangents.append([a, cp(q, a)])
        phi = (1 + B(5).sqrt()) / 2
        cv = lambda pair: B(pair[0]) + B(pair[1]) * phi
        norm = cv(dp(q, q)).sqrt()
        anorm = cv(dp(a, a)).sqrt()
        scales.extend([anorm / norm, anorm])
    rows = []
    for i, j in bonds:
        row = [(0, 0)] * 64
        for u in range(2):
            row[2 * i + u] = dp(raw[j], tangents[i][u])
            row[2 * j + u] = dp(raw[i], tangents[j][u])
        rows.append([row[c] for c in ids])
    return rows, [scales[i] for i in ids]


def make():
    from scipy.linalg import qr

    rows, _ = equations()
    big = [[a for a, b in r] + [b for a, b in r] for r in rows] + [
        [b for a, b in r] + [a + b for a, b in r] for r in rows
    ]
    ref, rank = fmpq_mat(big).rref()
    assert rank == 112
    pivots = [next(j for j in range(122) if ref[i, j]) for i in range(rank)]
    vec = []
    for free in sorted(set(range(122)) - set(pivots)):
        x = [F(0)] * 122
        x[free] = F(1)
        for i, j in enumerate(pivots):
            x[j] = -F(str(ref[i, free]))
        vec.append(list(zip(x[:61], x[61:])))
    vals = np.array(
        [[float(a) + float(b) * (1 + np.sqrt(5)) / 2 for a, b in q] for q in vec]
    )
    _, _, pivot = qr(vals.T, pivoting=True)
    out = [[[str(a), str(b)] for a, b in vec[j]] for j in pivot[:5]]
    (HERE / "flexes.json").write_text(json.dumps(out, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    make()
