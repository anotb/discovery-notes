# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1", "python-flint==0.9.0"]
# ///
"""Prove a nearby exact pyramid rule using ordinary Cartesian moments and a contraction map."""

import argparse
import csv
import os
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from flint import arb, arb_mat, ctx, fmpq
from scipy.linalg import inv, qr


def ball(q):
    return arb(fmpq(q.numerator, q.denominator))


def expected(a, b, c):
    if a % 2 or b % 2:
        return Q(0)
    return Q(
        3 * factorial(a + b + 2) * factorial(c),
        (a + 1) * (b + 1) * factorial(a + b + c + 3),
    )


def setup(path):
    with path.open() as stream:
        rows = [
            (Q(r["x"]), Q(r["y"]), Q(r["z"]), Q(r["volume_weight"]) * 3 / 4)
            for r in csv.DictReader(stream)
        ]
    assert len(rows) == 22
    center = []
    gather = []
    for x, y, z, w in rows[:8]:
        assert x == y
        i = len(center)
        center.extend((x, z, w))
        gather.append((i, i, i + 1, i + 2))
    for (x, y, z, w), twin in zip(rows[8::2], rows[9::2]):
        assert twin == (y, x, z, w) and x != y
        i = len(center)
        center.extend((x, y, z, w))
        gather.extend(((i, i + 1, i + 2, i + 3), (i + 1, i, i + 2, i + 3)))
    powers = [
        (a, b, c)
        for total in range(7)
        for a in range(total + 1)
        for b in range(total - a + 1)
        for c in [total - a - b]
        if a >= b
    ]
    assert len(powers) == 50
    return rows, center, gather, powers


def evaluate(point, gather, powers):
    f = [-ball(expected(*p)) for p in powers]
    jac = [[arb(0) for _ in point] for _ in powers]
    for ix, iy, iz, iw in gather:
        x, y, z, w = (point[k] for k in (ix, iy, iz, iw))
        xp, yp, zp = ([v**i for i in range(8)] for v in (x, y, z))
        for r, (a, b, c) in enumerate(powers):
            mon = xp[a] * yp[b] * zp[c]
            f[r] += w * mon
            jac[r][iw] += mon
            if a:
                jac[r][ix] += w * a * xp[a - 1] * yp[b] * zp[c]
            if b:
                jac[r][iy] += w * b * xp[a] * yp[b - 1] * zp[c]
            if c:
                jac[r][iz] += w * c * xp[a] * yp[b] * zp[c - 1]
    return f, jac


def verify(path):
    ctx.prec = 192
    rows, center, gather, powers = setup(path)
    base = list(map(ball, center))
    f0, j0 = evaluate(base, gather, powers)
    guess = np.array([[float(v) for v in row] for row in j0])
    pivots = sorted(
        map(int, qr(guess, mode="economic", pivoting=True)[2][: len(powers)])
    )
    frozen = sorted(set(range(len(center))) - set(pivots))
    # The floating inverse is only a candidate preconditioner. Its binary64
    # entries become exact dyadics. No accuracy guarantee from LAPACK is used.
    A = arb_mat(inv(guess[:, pivots]).tolist())
    fcol = arb_mat([[v] for v in f0])
    radius = ball(Q(1, 10**12))
    box = [x + arb(0, radius) if i in pivots else x for i, x in enumerate(base)]
    _, jbox = evaluate(box, gather, powers)
    jj = arb_mat([[row[i] for i in pivots] for row in jbox])
    ident = arb_mat(np.eye(len(pivots)).tolist())
    delta = ident - A * jj
    lip = max(
        sum((abs(delta[i, j]) for j in range(len(pivots))), arb(0)).upper()
        for i in range(len(pivots))
    )
    displacement = max(abs(x).upper() for x in (A * fcol).entries())
    assert lip < 1 and displacement + lip * radius < radius
    # Invertibility of A follows from ||I-AJ|| < 1 for a square J.
    gaps = [min(z, 1 - z, w, 1 - z - abs(x), 1 - z - abs(y)) for x, y, z, w in rows]
    pairs = [
        max(abs(a - b) for a, b in zip(row[:3], other[:3]))
        for i, row in enumerate(rows)
        for other in rows[:i]
    ]
    assert min(gaps) > Q(2, 10**12) and min(pairs) > Q(2, 10**12)
    degree7 = sum((box[w] * box[z] ** 7 for _, _, z, w in gather), arb(0)) - ball(
        expected(0, 0, 7)
    )
    assert not degree7.contains(0)
    print(
        "file", path.name, "equations", len(powers), "fixed Cartesian indices", frozen
    )
    print("center max residual", max(abs(v).upper() for v in f0))
    print("radius", radius, "displacement upper", displacement, "Lipschitz upper", lip)
    print(
        "min weight",
        float(min(row[3] for row in rows)),
        "min Cartesian domain slack",
        float(min(gaps)),
    )
    print(
        "min pair L-inf distance", float(min(pairs)), "normalized z**7 defect", degree7
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "candidate",
        nargs="?",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "nodes.csv",
    )
    verify(parser.parse_args().candidate)
