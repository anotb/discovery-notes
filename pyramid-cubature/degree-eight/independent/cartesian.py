# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Prove a nearby exact pyramid rule using ordinary Cartesian moments and a contraction map."""

import argparse
import csv
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

from flint import arb, arb_mat, ctx, fmpq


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
    with path.open() as source:
        rows = [
            (Q(r["x"]), Q(r["y"]), Q(r["z"]), Q(r["volume_weight"]) * 3 / 4)
            for r in csv.DictReader(source)
        ]
    assert len(rows) == 41
    center = []
    gather = []
    for x, y, z, w in rows[:13]:
        assert x == y
        i = len(center)
        center.extend((x, z, w))
        gather.append((i, i, i + 1, i + 2))
    for (x, y, z, w), twin in zip(rows[13::2], rows[14::2]):
        assert twin == (y, x, z, w) and x != y
        i = len(center)
        center.extend((x, y, z, w))
        gather.extend(((i, i + 1, i + 2, i + 3), (i + 1, i, i + 2, i + 3)))
    powers = [
        (a, b, c)
        for total in range(9)
        for a in range(total + 1)
        for b in range(total - a + 1)
        for c in [total - a - b]
        if a >= b
    ]
    assert (len(powers), len(center)) == (95, 95)
    return rows, center, gather, powers


def evaluate(point, gather, powers):
    f = [-ball(expected(*p)) for p in powers]
    jac = [[arb(0) for _ in point] for _ in powers]
    for ix, iy, iz, iw in gather:
        x, y, z, w = (point[k] for k in (ix, iy, iz, iw))
        xp, yp, zp = ([v**i for i in range(10)] for v in (x, y, z))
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
    # Any preconditioner suffices if the inequalities below pass.
    # Use the exact dyadic midpoint of each entry of an Arb inverse.
    m = len(center)
    inv = arb_mat(j0).inv()
    A = arb_mat([[inv[i, j].mid() for j in range(m)] for i in range(m)])
    fcol = arb_mat([[v] for v in f0])
    radius = arb(2) ** -66
    box = [x + arb(0, radius) for x in base]
    _, jbox = evaluate(box, gather, powers)
    jj = arb_mat(jbox)
    ident = arb_mat([[int(i == j) for j in range(m)] for i in range(m)])
    delta = ident - A * jj
    lip = max(
        sum((abs(delta[i, j]) for j in range(m)), arb(0)).upper() for i in range(m)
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
    assert min(gaps) > Q(2, 2**66) and min(pairs) > Q(2, 2**66)
    # This on-mirror node is the only point at its height. Its nonzero
    # diagonal coordinate precludes all other square symmetries.
    x, _, z, _ = rows[0]
    assert abs(x) > Q(1, 100) and all(abs(z - row[2]) > Q(2, 2**66) for row in rows[1:])
    degree9 = sum((box[w] * box[z] ** 9 for _, _, z, w in gather), arb(0)) - ball(
        expected(0, 0, 9)
    )
    assert not degree9.contains(0)
    print("file", path.name, "equations", len(powers))
    print("center max residual", max(abs(v).upper() for v in f0))
    print("radius", radius, "displacement upper", displacement, "Lipschitz upper", lip)
    print(
        "min weight",
        float(min(row[3] for row in rows)),
        "min Cartesian domain slack",
        float(min(gaps)),
    )
    print(
        "min pair L-inf distance", float(min(pairs)), "normalized z**9 defect", degree9
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "candidate",
        nargs="?",
        default=Path(__file__).resolve().parents[1] / "nodes.csv",
        type=Path,
    )
    verify(parser.parse_args().candidate)
