"""Independent critical quartic via the sphere graph chart and polarized energy values."""

import argparse
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial, prod

import numpy as np
from flint import arb, arb_mat, arb_series, ctx, fmpq

ctx.prec = 160
ctx.cap = 5
PAIRS = list(combinations_with_replacement(range(5), 2))
BRACKETS = {
    "yukawa": ("37.7112715", "37.7112716"),
    "riesz": ("24.8144297", "24.8144298"),
}


def exact(value):
    x = Fraction(value)
    return arb(fmpq(x.numerator, x.denominator))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return [
        a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
        for i in range(3)
    ]


def normalized(a):
    s = dot(a, a).sqrt()
    return [e / s for e in a]


def cartesian_shell():
    phi = (1 + arb(5).sqrt()) / 2
    points = []
    for raw in [(0, 1, phi), (0, phi, 1 / phi), (1, 1, 1)]:
        for turn in range(1 if raw == (1, 1, 1) else 3):
            xyz = raw[turn:] + raw[:turn]
            sites = [i for i in range(3) if xyz[i] != 0]
            for signs in product((-1, 1), repeat=len(sites) - 1):
                p = list(map(arb, xyz))
                for i, sg in zip(sites[1:], signs):
                    p[i] *= sg
                p = normalized(p)
                points.extend([p, [-v for v in p]])
    assert len(points) == 32
    axes = []
    for p in points[::2]:
        idx = int(np.argmin([abs(float(v)) for v in p]))
        a = normalized(cross([int(i == idx) for i in range(3)], p))
        axes.append([a, cross(p, a)])
    # A slice transverse to physical rotations. The first representative's
    # displacement and one displacement at the second representative fix them.
    rot = cross(points[0], points[2])
    ix = max(range(2), key=lambda k: abs(float(dot(rot, axes[1][k]))))
    assert abs(dot(rot, axes[1][ix])) > exact("0.1")
    even = [k for k in range(32) if k not in [0, 1, 2 + ix]]
    return points, axes, even


def coeff(A, t, kind):
    q = arb_series([2 - 2 * A, 1], prec=5)
    scale = exact(".64")
    if kind == "yukawa":
        r = q.sqrt()
        series = ((scale - r) * t).exp() / r
    else:
        series = ((scale.log() - q.log() / 2) * t).exp() / t
    return [series[i] for i in range(5)]


def prepare(p, ax):
    terms = []
    for i, j in combinations(range(32), 2):
        A = dot(p[i], p[j])
        arr = []
        for site, other in ((i, j), (j, i)):
            for h, u in enumerate(ax[site // 2]):
                arr.append(
                    (site, 2 * (site // 2) + h, (-1) ** (site % 2), u, dot(u, p[other]))
                )
        geom = []
        for s, a, sg, u, q in arr:
            for z, b, sh, v, l in arr:
                h = (2 * A if s == z else -2) * dot(u, v)
                geom.append((a, b, sg * sh, h, 8 * q * l))
        terms.append((i, j, A, arr, geom))
    return terms


def hessians(terms, t, kind, even):
    ho, he = arb_mat(32, 32), arb_mat(32, 32)
    fs = []
    for i, j, A, arr, geom in terms:
        f = coeff(A, t, kind)
        fs.append(f)
        for a, b, sign, q, v in geom:
            val = q * f[1] + v * f[2]
            ho[a, b] += val
            he[a, b] += sign * val
    return ho, arb_mat([[he[i, j] for j in even] for i in even]), fs


def mid(a):
    return np.array(a.tolist(), dtype=float)


def proposal(a):
    k = 2**32
    return arb_mat(
        [[exact(Fraction(round(k * float(t)), k)) for t in row] for row in a]
    )


def positive(a):
    # No approximate pivots are used for acceptance.
    chol = np.linalg.cholesky(mid(a))
    p = proposal(np.linalg.inv(chol.T))
    b = p.transpose() * a * p
    for i in range(b.nrows()):
        assert b[i, i] > sum(abs(b[i, j]) for j in range(b.ncols()) if i != j)
    # Strict positivity of a full square congruence implies that of a.


def axial_quartic(points, axes, kernel, G, order):
    # The 5-fold axis passes through an icosahedron vertex. The 3-fold axis
    # passes through a dodecahedron vertex (an icosahedral face normal).
    axis = points[0 if order == 5 else 12]
    c = (arb(5).sqrt() - 1) / 4 if order == 5 else exact("-0.5")
    s = (1 - c * c).sqrt()

    def rotate(v):
        w = cross(axis, v)
        a = dot(axis, v)
        return [c * v[i] + s * w[i] + (1 - c) * axis[i] * a for i in range(3)]

    action = arb_mat(32, 32)
    permutation = []
    for k, p in enumerate(points[::2]):
        q = rotate(p)
        candidates = [
            i for i, point in enumerate(points) if dot(q, point) > exact(".9999")
        ]
        assert len(candidates) == 1
        dest = candidates[0]
        if k < 6:
            permutation.append(dest // 2)
        # By the icosahedron's known symmetry the closest point is the exact
        # image; check the algebraic coordinate differences enclose zero too.
        assert all((points[dest][i] - q[i]).contains(0) for i in range(3))
        for i in range(2):
            v = rotate(axes[k][i])
            for j in range(2):
                action[2 * (dest // 2) + j, 2 * k + i] = dot(axes[dest // 2][j], v)
    ident = arb_mat([[int(i == j) for j in range(32)] for i in range(32)])
    cycle = ident
    total = ident
    for _ in range(1, order):
        cycle = action * cycle
        total = total + cycle
    metric = kernel.transpose() * kernel
    seeds = kernel.transpose() * total
    col = int(np.argmax(np.linalg.norm(mid(seeds), axis=0)))
    z = metric.solve(arb_mat([[seeds[i, col]] for i in range(5)]))
    norm = (z.transpose() * metric * z)[0, 0]
    assert norm > 0
    feature = arb_mat([[z[i, 0] * z[j, 0] / norm] for i, j in PAIRS])
    return (feature.transpose() * G * feature)[0, 0], tuple(permutation)


def axis_orbits(gens):
    identity = tuple(range(6))
    group = {identity}
    todo = [identity]
    while todo:
        y = todo.pop()
        for g in gens:
            v = tuple(g[i] for i in y)
            if v not in group:
                group.add(v)
                todo.append(v)
    assert len(group) == 60
    dimension = {2: 0, 4: 0}
    for perm in group:
        seen = set()
        # Molien series for the zero-sum part of the six-axis permutation
        # representation: (1-t) times the product of (1-t^cycle)^(-1).
        co = [1, -1, 0, 0, 0]
        for index in range(6):
            if index in seen:
                continue
            cycle = 0
            i = index
            while i not in seen:
                seen.add(i)
                cycle += 1
                i = perm[i]
            for d in range(cycle, 5):
                co[d] += co[d - cycle]
        for d in dimension:
            dimension[d] += co[d]
    assert dimension == {2: 60, 4: 120}
    for triple in combinations(range(6), 3):
        orbit = {tuple(sorted(g[i] for i in triple)) for g in group}
        assert len(orbit) == 10
        assert tuple(i for i in range(6) if i not in triple) not in orbit


def kernels(terms, even, kind):
    a, b = map(Fraction, BRACKETS[kind])
    O, E, _ = hessians(terms, exact((a + b) / 2), kind, even)
    values, v = np.linalg.eigh(mid(O))
    F, D = proposal(v[:, :5]), proposal(v[:, 5:])
    basis = proposal(v)
    positive(basis.transpose() * basis)
    initial_odd, initial_even, _ = hessians(terms, exact(a).union(exact(b)), kind, even)
    positive(D.transpose() * initial_odd * D)
    positive(initial_even)
    # The previously established unique fivefold crossing fixes the sign on
    # either side. Use its scalar Schur sign merely to tighten the enclosure.
    f0 = arb_mat([[F[i, 0]] for i in range(32)])
    for _ in range(10):
        t = (a + b) / 2
        O, _, _ = hessians(terms, exact(t), kind, even)
        h = D.transpose() * O * D
        coupling = D.transpose() * O * f0
        s = (f0.transpose() * O * f0 - coupling.transpose() * h.solve(coupling))[0, 0]
        if s > 0:
            a = t
        else:
            assert s < 0
            b = t
    O, E, fs = hessians(terms, exact(a).union(exact(b)), kind, even)
    h = D.transpose() * O * D
    positive(h)
    positive(E)
    return F - D * h.solve(D.transpose() * O * F), E, fs


def jet(z, p, ax, even, terms, fs, kernel, need_gradient):
    v = []
    for site in range(32):
        ab = [
            sum(kernel[2 * (site // 2) + l, k] * z[k] for k in range(5) if z[k])
            for l in range(2)
        ]
        v.append([sum(ab[l] * ax[site // 2][l][k] for l in range(2)) for k in range(3)])
    ns = [dot(x, x) for x in v]
    raw = arb(0)
    grad = [arb(0) for _ in range(32)]
    for (i, j, A, arr, _), f in zip(terms, fs):
        n, m = ns[i], ns[j]
        l, r = dot(v[i], p[j]), dot(v[j], p[i])
        q1 = -2 * (l + r)
        q2 = A * (n + m) - 2 * dot(v[i], v[j])
        q3 = m * l + n * r
        q4 = A * (n - m) * (n - m) / 4
        raw += (
            f[1] * q4
            + f[2] * (q2 * q2 + 2 * q1 * q3)
            + 3 * f[3] * q1 * q1 * q2
            + f[4] * q1 * q1 * q1 * q1
        )
        if not need_gradient:
            continue
        for site, k, sg, u, b in arr:
            other = j if site == i else i
            ab = dot(v[site], u)
            dq1 = -2 * b
            dq2 = 2 * A * ab - 2 * dot(v[other], u)
            dq3 = ns[other] * b + 2 * ab * (r if site == i else l)
            grad[k] += sg * (
                f[1] * dq3 + 2 * f[2] * (q1 * dq2 + dq1 * q2) + 3 * f[3] * q1 * q1 * dq1
            )
    return raw, [grad[i] for i in even]


def verify(kind):
    pts, axes, even = cartesian_shell()
    data = prepare(pts, axes)
    kernel, H, coefficients = kernels(data, even, kind)
    values = {}
    grad = {}
    for degree in range(5):
        for tup in combinations_with_replacement(range(5), degree):
            z = tuple(tup.count(i) for i in range(5))
            if degree == 0:
                values[z] = arb(0)
                continue
            f, g = jet(z, pts, axes, even, data, coefficients, kernel, degree <= 2)
            values[z] = f
            if degree == 1 or (degree == 2 and all(z[i] <= 1 for i in range(5))):
                grad[tup] = g
    Hcols = []
    for i, j in PAIRS:
        Hcols.append(
            grad[i,]
            if i == j
            else [u - v - w for u, v, w in zip(grad[i, j], grad[i,], grad[j,])]
        )
    C = arb_mat(Hcols).transpose()
    corr = C.transpose() * H.solve(C) / 2
    # Interpolate the bare homogeneous quartic from integer energy directions.
    # 4th mixed forward differences kill all lower-degree coordinate terms.
    G = arb_mat(15, 15)
    for tup in combinations_with_replacement(range(5), 4):
        alpha = tuple(tup.count(i) for i in range(5))
        val = sum(
            (-1) ** (4 - sum(b))
            * prod(comb(a, y) for a, y in zip(alpha, b))
            * values[b]
            for b in product(*(range(a + 1) for a in alpha))
        ) / prod(map(factorial, alpha))
        alloc = [
            (i, j, (1 if a == b else 2) * (1 if c == d else 2))
            for i, (a, b) in enumerate(PAIRS)
            for j, (c, d) in enumerate(PAIRS)
            if sorted((a, b, c, d)) == list(tup)
        ]
        val -= sum(corr[i, j] for i, j, w in alloc)
        total = sum(w for i, j, w in alloc)
        for i, j, w in alloc:
            G[i, j] = val * w / total
    # tr(Z^2) - tr(Z)^2 vanishes for Z=xx^T. Find a rational Gram
    # representative using only the midpoint eigenspectrum as a proposal.
    zero = arb_mat(15, 15)
    for k, (i, j) in enumerate(PAIRS):
        if i != j:
            zero[k, k] = 2
            ii, jj = PAIRS.index((i, i)), PAIRS.index((j, j))
            zero[ii, jj] = -1
            zero[jj, ii] = -1
    gm, zm = mid(G), mid(zero)
    cap = 2 ** int(np.ceil(np.log2(max(abs(gm).ravel()))))
    choices = [Fraction(j * cap, 512) for j in range(1, 257)]
    chosen = max(choices, key=lambda w: np.linalg.eigvalsh(gm + float(w) * zm)[0])
    G = G + exact(chosen) * zero
    margin = int(np.linalg.eigvalsh(mid(G))[0] / 2)
    assert margin > 0
    positive(
        G - arb_mat([[margin * int(i == j) for j in range(15)] for i in range(15)])
    )
    print(
        f"{kind}: interval quartic margin {margin} in the 15 quadratic monomials; Gram shift {chosen}"
    )
    by3, g3 = axial_quartic(pts, axes, kernel, G, 3)
    by5, g5 = axial_quartic(pts, axes, kernel, G, 5)
    axis_orbits([g3, g5])
    assert by3 > 0 and by5 > by3
    print(
        f"Equal physical tangent norm: threefold {by3}, fivefold {by5}, difference {by5 - by3}"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=BRACKETS)
    verify(parser.parse_args().model)
