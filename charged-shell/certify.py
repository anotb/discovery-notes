"""Interval bounds on the constrained Hessian of an icosahedral 32-charge shell."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
from fractions import Fraction
from itertools import combinations, product
import argparse
import json
from pathlib import Path
import numpy as np
from flint import arb, arb_mat, ctx, fmpq

if not __debug__:
    raise RuntimeError("Run Python without -O so all certificate checks are enabled.")

HERE = Path(__file__).resolve().parent
ctx.prec = 128


def B(x):
    a = Fraction(x)
    return arb(fmpq(a.numerator, a.denominator))


def dot(a, b):
    return sum(u * v for u, v in zip(a, b))


def cross(a, b):
    return [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]


def unit(a):
    d = dot(a, a).sqrt()
    return [v / d for v in a]


def basis(j):
    return [B(int(j == i)) for i in range(3)]


def geometry():
    phi = (1 + B(5).sqrt()) / 2
    verts = []
    for k in range(3):
        for a, b in product((-1, 1), repeat=2):
            q = unit([B(0), B(a), B(b) * phi])
            verts.append(q[k:] + q[:k])

    def near(i, j):
        value = dot(verts[i], verts[j])
        assert value > B(".44") or value < B(".44")
        return value > B(".44")

    faces = [
        unit([verts[i][s] + verts[j][s] + verts[k][s] for s in range(3)])
        for i, j, k in combinations(range(12), 3)
        if near(i, j) and near(j, k) and near(i, k)
    ]
    assert len(faces) == 20
    return verts + faces


def geometry_matrices():
    pts = geometry()
    frames = []
    for p in pts:
        axis = min(range(3), key=lambda j: abs(float(p[j])))
        a = unit(cross(basis(axis), p))
        frames.append([a, cross(p, a)])
    # Remove both velocities at vertex 0. A rotation still fixing this vertex
    # gives vertex 1 a velocity parallel to p0 cross p1. Delete a nonzero component.
    rotation = cross(pts[0], pts[1])
    axis = max(range(2), key=lambda j: abs(float(dot(rotation, frames[1][j]))))
    assert abs(dot(rotation, frames[1][axis])) > B(".1")
    ids = [k for k in range(64) if k not in (0, 1, 2 + axis)]
    loc = {k: j for j, k in enumerate(ids)}
    pairs = []
    for i, j in combinations(range(32), 2):
        d = [a - b for a, b in zip(pts[i], pts[j])]
        r = dot(d, d).sqrt()
        pairs.append((r, i, j, d))
    pairs.sort(key=lambda v: float(v[0]))
    buckets = []
    for r, i, j, d in pairs:
        if not buckets or float(r) - float(buckets[-1][0][0]) > 1e-5:
            buckets.append([])
        buckets[-1].append((r, i, j, d))
    assert [len(b) for b in buckets] == [60, 30, 30, 60, 60, 60, 60, 30, 30, 60, 16]
    shells = []
    for bucket in buckets:
        rad = bucket[0][0]
        A, L, W = (arb_mat(61, 61) for _ in range(3))
        for r, i, j, d in bucket:
            assert r > B("0.64")
            rad = rad.union(r)
            vs = [(2 * i + u, frames[i][u], 1) for u in range(2)] + [
                (2 * j + u, frames[j][u], -1) for u in range(2)
            ]
            for k, v, sg in vs:
                if k not in loc:
                    continue
                for m, w, sh in vs:
                    if m not in loc:
                        continue
                    x, y = loc[k], loc[m]
                    A[x, y] += sg * sh * dot(d, v) * dot(d, w)
                    L[x, y] += sg * sh * dot(v, w)
                    if sg == sh:
                        W[x, y] += dot(v, w)
        shells.append((rad, A, L, W))
    return shells


def nominal(S):
    return [
        (float(r), *[np.array(m.tolist(), dtype=float) for m in rest]) for r, *rest in S
    ]


def coeff(r, r0, lo, hi, kind, rigorous, upper):
    if kind == "yukawa":
        exp = (lambda z: z.exp()) if rigorous else np.exp
        lowE = exp(-hi * (r - r0))
        highE = exp(-lo * (r - r0))
        k = hi if upper else lo
        stretch = (k**2 / r**3 + 3 * k / r**4 + 3 / r**5) * (highE if upper else lowE)
        stress_high = (hi / r**2 + 1 / r**3) * highE
        stress_low = (lo / r**2 + 1 / r**3) * lowE
    else:
        lowE = (r0 / r) ** hi
        highE = (r0 / r) ** lo
        stretch = (hi + 2) * highE / r**4 if upper else (lo + 2) * lowE / r**4
        stress_high = highE / r**2
        stress_low = lowE / r**2
    values = (
        (stretch, -stress_low, r**2 * stress_high / 2)
        if upper
        else (stretch, -stress_high, r**2 * stress_low / 2)
    )
    if rigorous:
        return tuple(z.upper() if upper else z.lower() for z in values)
    return values


def bound(S, lo, hi, kind, rigorous=False, upper=False):
    matrix = arb_mat(61, 61) if rigorous else np.zeros((61, 61))
    for r, A, L, W in S:
        a, b, c = coeff(
            r, B(".64") if rigorous else 0.64, lo, hi, kind, rigorous, upper
        )
        matrix += A * a + L * b + W * c
    return matrix


def precondition(M):
    # Dyadic approximation, verified only through the subsequent congruence.
    try:
        root = np.linalg.cholesky(M)
        return np.linalg.inv(root.T)
    except np.linalg.LinAlgError:
        return None


def dyadic_matrix(a):
    den = 2**38
    return arb_mat([[fmpq(round(float(v) * den), den) for v in row] for row in a])


def verify_inertia(matrix, P, negative):
    trans = dyadic_matrix(P)
    test = trans.transpose() * matrix * trans
    sign = []
    for i in range(test.nrows()):
        radius = sum(abs(test[i, j]) for j in range(test.ncols()) if i != j)
        if test[i, i] > radius:
            sign.append(1)
        elif test[i, i] < -radius:
            sign.append(-1)
        else:
            raise ValueError(f"Row {i} cannot be signed by strict diagonal dominance")
    assert sign.count(-1) == negative


def transition(S, kind, lo, hi):
    lower = bound(S, lo, hi, kind, True)
    upper = bound(S, lo, hi, kind, True, upper=True)
    zero = B(0)
    base_lo = bound(S, zero, zero, kind, True)
    base_hi = bound(S, zero, zero, kind, True, upper=True)
    # In the invariant metric H(0), exactly five eigenvalues lie below 1/100
    # everywhere on the bracket. These eigenspaces are rotation-group invariant.
    for pencil in (lower - base_hi / 100, upper - base_lo / 100):
        val, U = np.linalg.eigh(np.array(pencil.tolist(), dtype=float))
        verify_inertia(pencil, U / np.sqrt(abs(val)), 5)
    # Upper bound for H'(k)-H(k); all three coefficient matrices are PSD.
    mid = lo.union(hi)
    diff = arb_mat(61, 61)
    r0 = B(".64")
    for r, A, L, W in S:
        if kind == "yukawa":
            delta = r - r0
            E = (-mid * delta).exp()
            f = mid**2 / r**3 + 3 * mid / r**4 + 3 / r**5
            fp = 2 * mid / r**3 + 3 / r**4
            g = mid / r**2 + 1 / r**3
            gp = 1 / r**2
            sa = E * (fp - (delta + 1) * f)
            sb = E * ((delta + 1) * g - gp)
        else:
            delta = (r / r0).log()
            E = (-mid * delta).exp()
            sa = E * (1 - (mid + 2) * (delta + 1)) / r**4
            sb = E * (delta + 1) / r**2
        sc = -sb * r**2 / 2
        diff += A * sa.upper() + L * sb.upper() + W * sc.upper()
    P = precondition(-np.array(diff.tolist(), dtype=float))
    assert P is not None
    verify_inertia(-diff, P, 0)
    print(
        "Five-dimensional spectral band separated. The exponentially rescaled Hessian decreases strictly on the bracket."
    )


SCALE = 10**10
RANGES = {"yukawa": (377112715000, 377112716000), "riesz": (248144297000, 248144298000)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("kind", choices=RANGES)
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    kind = args.kind
    S = geometry_matrices()
    M = nominal(S)
    stop, right = RANGES[kind]
    pending = [(0, stop)]
    leaves = []
    path = HERE / (kind + "-intervals.json")
    if args.verify:
        leaves = json.loads(path.read_bytes())
        assert (
            leaves[0][0] == 0
            and leaves[-1][1] == stop
            and all(a < b for a, b in leaves)
        )
        assert all(leaves[i][1] == leaves[i + 1][0] for i in range(len(leaves) - 1))
        pending = leaves.copy()
    while pending:
        a, b = pending.pop()
        G = bound(M, a / SCALE, b / SCALE, kind)
        P = precondition(G)
        if args.verify:
            assert P is not None
            verify_inertia(
                bound(S, B(Fraction(a, SCALE)), B(Fraction(b, SCALE)), kind, True), P, 0
            )
        elif P is not None:
            leaves.append((a, b))
        else:
            assert b - a >= 2
            mid = (a + b) // 2
            pending.extend([(a, mid), (mid, b)])
    if not args.verify:
        leaves.sort()
        path.write_text(json.dumps(leaves) + "\n")
    k = B(Fraction(right, SCALE))
    point = bound(S, k, k, kind, True)
    vals, V = np.linalg.eigh(np.array(point.tolist(), dtype=float))
    verify_inertia(point, V / np.sqrt(abs(vals)), 5)
    verify_inertia(bound(S, k, k, kind, True, upper=True), V / np.sqrt(abs(vals)), 5)
    transition(S, kind, B(Fraction(stop, SCALE)), k)
    print(
        kind,
        len(leaves),
        "closed stable intervals. Five negative and 56 positive directions at",
        right / SCALE,
    )


if __name__ == "__main__":
    main()
