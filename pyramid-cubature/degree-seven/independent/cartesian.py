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
    assert len(rows) == 30 and len(set(rows)) == 30
    center, gather, seen = [], [], set()
    axis, pairs, fours = 0, 0, 0
    for x, y, z, w in rows:
        if (x, y, z, w) in seen:
            continue
        i = len(center)
        if x == y == 0:
            axis += 1
            center.extend((z, w))
            xvar, yvar = (0, 0), (0, 0)
            iz, iw = i, i + 1
        elif x == y or x == -y:
            pairs += 1
            center.extend((x, z, w))
            xvar, yvar = (i, 1), (i, 1 if x == y else -1)
            iz, iw = i + 1, i + 2
        else:
            fours += 1
            center.extend((x, y, z, w))
            xvar, yvar = (i, 1), (i + 1, 1)
            iz, iw = i + 2, i + 3
        for exchange in (False, True):
            (j, sx), (k, sy) = (yvar, xvar) if exchange else (xvar, yvar)
            for sign in (1, -1):
                sx1, sy1 = sign * sx, sign * sy
                row = (sx1 * center[j], sy1 * center[k], z, w)
                assert row in rows
                if row not in seen:
                    seen.add(row)
                    gather.append((j, sx1, k, sy1, iz, iw))
    assert (axis, pairs, fours, len(seen)) == (2, 10, 2, 30)
    powers = [
        (a, b, t - a - b)
        for t in range(8)
        for a in range(t + 1)
        for b in range(t - a + 1)
        if a >= b and (a + b) % 2 == 0
    ]
    assert (len(powers), len(center)) == (40, 42)
    return rows, center, gather, powers


def evaluate(point, gather, powers):
    f = [-ball(expected(*p)) for p in powers]
    jac = [[arb(0) for _ in point] for _ in powers]
    for ix, sx, iy, sy, iz, iw in gather:
        x, y, z, w = sx * point[ix], sy * point[iy], point[iz], point[iw]
        xp, yp, zp = ([v**i for i in range(10)] for v in (x, y, z))
        for r, (a, b, c) in enumerate(powers):
            mon = xp[a] * yp[b] * zp[c]
            f[r] += w * mon
            jac[r][iw] += mon
            if a:
                jac[r][ix] += sx * w * a * xp[a - 1] * yp[b] * zp[c]
            if b:
                jac[r][iy] += sy * w * b * xp[a] * yp[b - 1] * zp[c]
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
    # This nonsingular minor was suggested numerically once. The interval
    # test below verifies it anew using only exact decimals and Arb.
    free = [i for i in range(42) if i not in (24, 36)]
    m = len(free)
    inv = arb_mat([[row[j] for j in free] for row in j0]).inv()
    A = arb_mat([[inv[i, j].mid() for j in range(m)] for i in range(m)])
    fcol = arb_mat([[v] for v in f0])
    radius = arb(2) ** -66
    box = [x + arb(0, radius) if i in free else x for i, x in enumerate(base)]
    _, jbox = evaluate(box, gather, powers)
    jj = arb_mat([[row[j] for j in free] for row in jbox])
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
    degree8 = sum((box[w] * box[z] ** 8 for *_, z, w in gather), arb(0)) - ball(
        expected(0, 0, 8)
    )
    assert not degree8.contains(0)
    # Two isolated four-point orbits force exact algebraic coordinates.
    # Check their isolation and the rational Gaussian moment identities.
    levels = {}
    for row in rows:
        levels.setdefault(row[2], []).append(row)
    quartets = sorted((z, group) for z, group in levels.items() if len(group) == 4)
    assert len(quartets) == 2
    assert quartets[1][0] - quartets[0][0] > Q(1, 10)
    assert all(
        abs(group[0][0] ** 2 - group[0][1] ** 2) > Q(1, 10) for _, group in quartets
    )
    f = lambda k: 2 * expected(4, 0, k) - 2 * expected(2, 2, k)
    g = lambda k: 2 * expected(6, 0, k) - 2 * expected(4, 2, k)
    assert all(f(k + 2) - Q(2, 5) * f(k + 1) + Q(1, 45) * f(k) == 0 for k in (0, 1))
    heights = (Q(1, 15), Q(1, 3))

    def solve(total, first):
        hi = (first - heights[0] * total) / (heights[1] - heights[0])
        return (total - hi, hi)

    for (z, group), height, a, b in zip(
        quartets, heights, solve(f(0), f(1)), solve(g(0), g(1))
    ):
        r2 = b / a
        weight = a / (4 * r2**2)
        x, y, _, w = group[0]
        assert abs(z - height) < Q(1, 2**66) and abs(w - weight) < Q(1, 2**66)
        assert abs(x * x + y * y - r2) < Q(5, 2**66)
        print(
            "axis quartet (height, radius squared, volume weight)",
            height,
            r2,
            weight * 4 / 3,
        )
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
        "min pair L-inf distance", float(min(pairs)), "normalized z**8 defect", degree8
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
