"""Enclose the discrete thermal conductance, including the trial field's solve error."""

from collections import deque
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path

import numpy as np
from flint import arb, ctx, fmpq

from bracket import CORNERS, cross, dot


def binary64(x):
    return arb(fmpq(*float(x).as_integer_ratio()))


def subset(coordinates, ids):
    return [coordinates[i] for i in ids]


def difference(a, b):
    return [x - y for x, y in zip(a, b)]


def basis(u, v):
    shape = [(1 + i * u) * (1 + j * v) / 4 for i, j in CORNERS]
    du = [i * (1 + j * v) / 4 for i, j in CORNERS]
    dv = [j * (1 + i * u) / 4 for i, j in CORNERS]
    return du, dv, shape


def polynomial(coefficients, x):
    y = 0
    for c in reversed(coefficients):
        y = y * x + c
    return y


def derivative(p):
    return [i * c for i, c in enumerate(p) if i]


def legendre(n):
    prev, cur = [Q(1)], [Q(0), Q(1)]
    if n == 0:
        return prev
    for k in range(2, n + 1):
        a = [Q(0)] + [(2 * k - 1) * v for v in cur]
        for j, v in enumerate(prev):
            a[j] -= (k - 1) * v
        prev, cur = cur, [v / k for v in a]
    return cur


def roots(coefficients):
    if len(coefficients) == 1:
        return []
    # Numerical roots propose intervals only. Opposite exact rational signs
    # and disjointness enclose all roots of the known-degree polynomial.
    estimates = np.sort(
        np.polynomial.polynomial.polyroots(list(map(float, coefficients)))
    )
    intervals = []
    for v in estimates:
        assert np.isreal(v)
        x = Q.from_float(float(v))
        a, b = x - Q(1, 2**32), x + Q(1, 2**32)
        fa, fb = polynomial(coefficients, a), polynomial(coefficients, b)
        assert fa * fb < 0 and -1 < a < b < 1
        assert not intervals or a > intervals[-1][1]
        for _ in range(120):
            mid = (a + b) / 2
            fm = polynomial(coefficients, mid)
            if fm == 0:
                a = b = mid
                break
            if fm * fa < 0:
                b = mid
            else:
                a, fa = mid, fm
        intervals.append((a, b))
    exact = lambda x: arb(fmpq(x.numerator, x.denominator))
    return [exact(a).union(exact(b)) for a, b in intervals]


def quadratures(n):
    pn = legendre(n)
    prev = legendre(n - 1)
    convert = lambda q: [arb(fmpq(a.numerator, a.denominator)) for a in q]
    derivative_pn = convert(derivative(pn))
    prev_arb = convert(prev)
    gauss = [
        (x, 2 / ((1 - x * x) * polynomial(derivative_pn, x) ** 2)) for x in roots(pn)
    ]
    lobatto = [
        (x, 2 / (n * (n - 1) * polynomial(prev_arb, x) ** 2))
        for x in [-arb(1), *roots(derivative(prev)), arb(1)]
    ]
    assert len(gauss) == len(lobatto) == n
    return [
        [(basis(x, y), wx * wy / 3) for (x, wx), (y, wy) in product(rule, repeat=2)]
        for rule in (gauss, lobatto)
    ]


def tet_step(points, values):
    e = [difference(p, points[0]) for p in points[1:]]
    co = [cross(e[1], e[2]), cross(e[2], e[0]), cross(e[0], e[1])]
    den = abs(dot(e[0], co[0]))
    for a, b in combinations(points, 2):
        edge = difference(a, b)
        assert 40000 * den > 36 * dot(edge, edge)
    w = [dot([v - values[0] for v in values[1:]], c) for c in zip(*co)]
    rr = [dot(w, c) / (6 * den) for c in co]
    return dot(w, w) / (6 * den), [-sum(rr), *rr]


def mapped(base, shape):
    return [[dot(cols, w) for cols in base] for w in shape]


def pyramid_step(points, values, rules, corners):
    # Columns of the four relative base positions. The physical coordinate is
    # apex + t B(u,v); the integration over t contributes the factor 1/3.
    base = list(zip(*(difference(p, points[-1]) for p in points[:4])))
    h = [v - values[-1] for v in values[:4]]
    determinants = []
    for shape in corners:
        bu, bv, b = mapped(base, shape)
        determinants.append(dot(cross(bu, bv), b))
    assert all(v > 0 for v in determinants) or all(v < 0 for v in determinants)
    energies = []
    residual = [arb(0) for i in range(5)]
    for rule_num, rule in enumerate(rules):
        energy = arb(0)
        for (du, dv, shape), weight in rule:
            bu, bv, b = mapped(base, (du, dv, shape))
            co = [cross(bv, b), cross(b, bu), cross(bu, bv)]
            den = abs(dot(bu, co[0]))
            assert den > 0
            hy = [dot(h, du), dot(h, dv), dot(h, shape)]
            w = [dot(col, hy) for col in zip(*co)]
            scale = weight / den
            energy += scale * dot(w, w)
            if rule_num == 0:
                c1, c2, c3 = [scale * dot(w, row) for row in co]
                for j in range(4):
                    residual[j] += du[j] * c1 + dv[j] * c2 + shape[j] * c3
                residual[4] -= c3
        energies.append(energy)
    return *energies, residual


def certify(order, xyz, tets, pyrs, cold, hot, values):
    v = [binary64(x) for x in values]
    assert len(xyz) == 5101 and len(cold) == len(hot) == 65 and cold.isdisjoint(hot)
    assert tets.shape == (16191, 4) and pyrs.shape == (2532, 5)
    assert all(v[i] == 0 for i in cold) and all(v[i] == 1 for i in hot)
    adj = [set() for _ in v]
    residual = [arb(0) for _ in v]
    tet_energy = arb(0)
    for ids in tets:
        energy, rr = tet_step(subset(xyz, ids), subset(v, ids))
        tet_energy += energy
        for i, j in combinations(ids, 2):
            adj[i].add(j)
            adj[j].add(i)
        for i, r in zip(ids, rr):
            residual[i] += r
    frontier = deque(cold | hot)
    depth = {j: 0 for j in frontier}
    while frontier:
        j = frontier.popleft()
        for i in adj[j]:
            if i not in depth:
                depth[i] = 1 + depth[j]
                frontier.append(i)
    assert len(depth) == len(v) and max(depth.values()) <= 17
    inverse_floor = 40000 * len(v) * max(depth.values())
    low = high = tet_energy
    rules = quadratures(order)
    corners = [basis(arb(i), arb(j)) for i, j in CORNERS]
    for ids in pyrs:
        eg, el, rr = pyramid_step(subset(xyz, ids), subset(v, ids), rules, corners)
        low += eg
        high += el
        for i, r in zip(ids, rr):
            residual[i] += r
    rsq = sum(r * r for i, r in enumerate(residual) if i not in cold and i not in hot)
    correction = inverse_floor * rsq
    lo = low - correction
    assert correction < arb("1e-17")
    return lo.lower(), low.upper(), high.upper()


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    ctx.prec = 128
    root = Path(__file__).resolve().parent
    mesh = np.load(root / "mesh/t19.npz", allow_pickle=False)
    trials = np.load(root / "pipe-trials.npz", allow_pickle=False)
    tet = mesh["pipe_tets"]
    pyr = mesh["nodes"][np.isin(mesh["ids"], mesh["pipe_pyr_ids"])]
    used = np.unique(np.r_[tet.ravel(), pyr.ravel()])
    xyz = [[binary64(x) for x in row] for row in mesh["xyz"][used]]
    tet, pyr = np.searchsorted(used, tet), np.searchsorted(used, pyr)
    cold = set(map(int, np.searchsorted(used, mesh["cold"])))
    hot = set(map(int, np.searchsorted(used, mesh["hot"])))
    assert np.array_equal(used[sorted(cold)], np.sort(mesh["cold"])) and np.array_equal(
        used[sorted(hot)], np.sort(mesh["hot"])
    )
    data = {}
    for order in (2, 4, 6):
        data[order] = certify(order, xyz, tet, pyr, cold, hot, trials[f"g{order}"])
        lo, g, hi = data[order]
        print(f"Order {order}: conductance bracket", lo.str(23), hi.str(23), flush=True)
    lo, _, hi = data[6]
    assert data[4][0] > arb("0.02051574538479399") and data[4][2] < arb(
        "0.02051574542149569"
    )
    loss_lo = 10**6 * (1 - data[2][1] / lo)
    loss_hi = 10**6 * (1 - data[2][0] / hi)
    print("Order-two relative underestimate in ppm:", loss_lo.str(14), loss_hi.str(14))
    assert loss_lo > arb("0.0805") and loss_hi < arb("0.0807")


if __name__ == "__main__":
    main()
