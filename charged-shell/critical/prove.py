"""The fourth variation after relaxing all positive-curvature directions."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
from itertools import combinations, combinations_with_replacement
from math import factorial
from pathlib import Path
import sys
import numpy as np
from flint import arb_mat, ctx

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from certify import B, geometry, unit, cross, basis, dot, dyadic_matrix, verify_inertia

ctx.prec = 128
BRACKETS = {
    "yukawa": ("37.7112715", "37.7112716"),
    "riesz": ("24.8144297", "24.8144298"),
}
PAIRS = list(combinations_with_replacement(range(5), 2))


def radial(r, t, potential):
    if potential == "riesz":
        coefficients = [(B(".64") / r) ** t / t]
        for n in range(4):
            coefficients.append(coefficients[-1] * (-t / 2 - n) / (r * r * (n + 1)))
        return coefficients
    exp = (-t * (r - B(".64"))).exp()
    coefficients = []
    a = [1]
    for n in range(5):
        coefficients.append(
            (-1) ** n
            * exp
            * sum(k * t**j * r ** (j - 2 * n - 1) for j, k in enumerate(a))
            / (2**n * factorial(n))
        )
        a = [
            (2 * n + 1 - j) * (a[j] if j < len(a) else 0) + (a[j - 1] if j > 0 else 0)
            for j in range(len(a) + 1)
        ]
    return coefficients


def local_basis():
    points = geometry()
    opposite = []
    for i, p in enumerate(points):
        keys = [j for j, q in enumerate(points) if dot(p, q) < B("-.999")]
        assert len(keys) == 1 and all(
            (p[k] + points[keys[0]][k]).contains(0) for k in range(3)
        )
        opposite.append(keys[0])
    # Opposite vertex signs are exact by the antipodal construction.
    representatives = [i for i, j in enumerate(opposite) if i < j]
    assert len(representatives) == 16
    spans = [None] * 32
    for k, i in enumerate(representatives):
        p = points[i]
        axis = min(range(3), key=lambda j: abs(float(p[j])))
        u = unit(cross(basis(axis), p))
        v = cross(p, u)
        spans[i] = (2 * k, 1, [u, v])
        spans[opposite[i]] = (2 * k, -1, [u, v])
    r = cross(points[representatives[0]], points[representatives[1]])
    # Rotation about the first site is fixed by one component of the second.
    j = max(range(2), key=lambda j: abs(float(dot(r, spans[representatives[1]][2][j]))))
    assert abs(dot(r, spans[representatives[1]][2][j])) > B(".1")
    even = [i for i in range(32) if i not in (0, 1, 2 + j)]
    generators = arb_mat(32, 3)
    for i in representatives:
        idx, _, frame = spans[i]
        for h in range(2):
            for a in range(3):
                generators[idx + h, a] = dot(frame[h], cross(basis(a), points[i]))
    projector = arb_mat([[B(int(i == j)) for j in range(32)] for i in range(32)])
    projector -= generators * (generators.transpose() * generators).solve(
        generators.transpose()
    )
    complement = arb_mat([[projector[i, j] for j in even] for i in range(32)])
    return points, spans, complement


def hessians(points, spans, complement, t, kind):
    H = [arb_mat(32, 32), arb_mat(32, 32)]
    terms = []
    for i, j in combinations(range(32), 2):
        p, q = points[i], points[j]
        A = dot(p, q)
        r = (2 - 2 * A).sqrt()
        f = radial(r, t, kind)
        terms.append((i, j, A, f))
        a, sg, aspan = spans[i]
        b, sh, bspan = spans[j]
        terms1 = [(a + h, sg, u, dot(u, q), 0) for h, u in enumerate(aspan)] + [
            (b + h, sh, u, dot(u, p), 1) for h, u in enumerate(bspan)
        ]
        for x, sgx, v, bx, side1 in terms1:
            for y, sgy, w, by, side2 in terms1:
                metric = dot(v, w)
                # Hessian of f(2-2 dot(n_i,n_j)) in normalized tangent chart.
                A2 = (2 * A * metric if side1 == side2 else -2 * metric) * f[1] + 8 * f[
                    2
                ] * bx * by
                H[0][x, y] += A2
                H[1][x, y] += sgx * sgy * A2
    E = complement.transpose() * H[1] * complement
    return H[0], E, terms


def linprod(a, b):
    return [a[i] * b[j] if i == j else a[i] * b[j] + a[j] * b[i] for i, j in PAIRS]


def symouter_update(G, a, b, k):
    for i in range(15):
        for j in range(i + 1):
            G[i, j] += k * (a[i] * b[j] + b[i] * a[j]) / 2


def quartic(points, spans, complement, terms, X):
    V = []
    for ind, sg, frame in spans:
        V.append(
            [
                [
                    frame[0][j] * X[ind, k] + frame[1][j] * X[ind + 1, k]
                    for j in range(3)
                ]
                for k in range(5)
            ]
        )
    ns = [[(1 if a == b else 2) * dot(v[a], v[b]) for a, b in PAIRS] for v in V]
    G = arb_mat(15, 15)
    C = arb_mat(32, 15)
    for i, j, A, f in terms:
        p, q = points[i], points[j]
        v, w = V[i], V[j]
        B1 = [dot(q, v[a]) + dot(p, w[a]) for a in range(5)]
        B2 = linprod(B1, B1)
        n, m = ns[i], ns[j]
        N = [x + y for x, y in zip(n, m)]
        c = [dot(v[a], w[b]) + (dot(v[b], w[a]) if a != b else 0) for a, b in PAIRS]
        s2 = [A * x - 2 * y for x, y in zip(N, c)]
        symouter_update(G, c, N, f[1])
        symouter_update(G, n, n, -3 * A * f[1] / 4)
        symouter_update(G, m, m, -3 * A * f[1] / 4)
        symouter_update(G, n, m, -A * f[1] / 2)
        symouter_update(G, s2, s2, f[2])
        symouter_update(G, B2, N, -4 * f[2])
        symouter_update(G, B2, s2, 12 * f[3])
        symouter_update(G, B2, B2, 16 * f[4])
        for site, other in [(i, j), (j, i)]:
            ind, sg, frame = spans[site]
            for h, y in enumerate(frame):
                row = ind + h
                by = sg * dot(y, points[other])
                D = [sg * dot(y, z) for z in V[site]]
                CY = [sg * dot(y, z) for z in V[other]]
                bd = linprod(B1, D)
                bc = linprod(B1, CY)
                for a in range(15):
                    C[row, a] += (
                        f[1] * (by * N[a] + 2 * bd[a])
                        - 4 * f[2] * by * s2[a]
                        + 8 * f[2] * (bc[a] - A * bd[a])
                        - 24 * f[3] * by * B2[a]
                    )
    for i in range(15):
        for j in range(i):
            G[j, i] = G[i, j]
    return G, complement.transpose() * C


def symmetric_gram(G):
    groups = {}
    for i, ab in enumerate(PAIRS):
        for j, cd in enumerate(PAIRS):
            groups.setdefault(tuple(sorted(ab + cd)), []).append((i, j))
    # Full-symmetrized quartic tensor in the coordinates x_i*x_j.
    H = arb_mat(15, 15)
    for keys in groups.values():
        total = sum(G[i, j] for i, j in keys)
        mult = [
            (1 if PAIRS[i][0] == PAIRS[i][1] else 2)
            * (1 if PAIRS[j][0] == PAIRS[j][1] else 2)
            for i, j in keys
        ]
        for (i, j), w in zip(keys, mult):
            H[i, j] = total * w / sum(mult)
    return H


def array(M):
    return np.array(M.tolist(), dtype=float)


def symmetry_coefficients(points, spans, X, gram):
    # Project the soft field onto the line fixed by a fifth-turn around p_0.
    axis = points[0]
    cosine = (B(5).sqrt() - 1) / 4
    sine = (1 - cosine**2).sqrt()

    def rotate(v):
        av = dot(axis, v)
        axv = cross(axis, v)
        return [
            cosine * v[j] + sine * axv[j] + (1 - cosine) * av * axis[j]
            for j in range(3)
        ]

    perm = []
    for p in points:
        Rp = rotate(p)
        near = [j for j, q in enumerate(points) if dot(Rp, q) > B("0.999")]
        assert len(near) == 1
        perm.append(near[0])
    assert sorted(perm) == list(range(32)) and all(
        perm[perm[perm[perm[perm[i]]]]] == i for i in range(32)
    )
    # Geometry is invariant exactly under this fifth-turn; intervals select the site labels.
    R = arb_mat(32, 32)
    for i, (idx, sg, fi) in enumerate(spans):
        if sg < 0:
            continue
        j = perm[i]
        jdx, _, fj = spans[j]
        for a in range(2):
            v = rotate(fi[a])
            for b in range(2):
                R[jdx + b, idx + a] = dot(fj[b], v)
    RX = X
    for _ in range(4):
        RX = X + R * RX
    M = X.transpose() * X
    cov = M.inv()
    coeff = M.solve(X.transpose() * RX)
    j = max(range(5), key=lambda j: sum(float(coeff[i, j]) ** 2 for i in range(5)))
    x = arb_mat([[coeff[i, j]] for i in range(5)])
    z = arb_mat([[x[i, 0] * x[j, 0]] for i, j in PAIRS])
    size = (x.transpose() * M * x)[0, 0]
    assert size > B(".01")
    pole = (z.transpose() * gram * z)[0, 0] / size**2
    mean = B(0)
    for a, (i, j) in enumerate(PAIRS):
        for b, (k, l) in enumerate(PAIRS):
            mean += (
                gram[a, b]
                * (
                    cov[i, j] * cov[k, l]
                    + cov[i, k] * cov[j, l]
                    + cov[i, l] * cov[j, k]
                )
                / 35
            )
    beta = (pole - mean) * 35 / 12
    alpha = mean - beta * 5 / 14
    assert beta > 0
    return alpha, beta


def triple_orbits(points):
    vertices = points[:12]
    axes = [
        p
        for i, p in enumerate(vertices)
        if all(dot(p, q) > B("-.999") for q in vertices[:i])
    ]
    assert len(axes) == 6
    c = (B(5).sqrt() - 1) / 4
    s = (1 - c * c).sqrt()
    generators = []
    for a in axes[:2]:
        g = []
        for p in axes:
            n = dot(a, p)
            ap = cross(a, p)
            rotated = [c * p[i] + s * ap[i] + (1 - c) * n * a[i] for i in range(3)]
            destinations = [
                j for j, q in enumerate(axes) if abs(dot(rotated, q)) > B(".999")
            ]
            assert len(destinations) == 1
            g.append(destinations[0])
        assert sorted(g) == list(range(6))
        generators.append(tuple(g))
    identity = tuple(range(6))
    group = {identity}
    stack = [identity]
    while stack:
        p = stack.pop()
        for g in generators:
            q = tuple(p[i] for i in g)
            if q not in group:
                group.add(q)
                stack.append(q)
    assert len(group) == 60
    t = (0, 1, 2)
    one = {tuple(sorted(g[j] for j in t)) for g in group}
    two = {tuple(i for i in range(6) if i not in u) for u in one}
    assert len(one) == len(two) == 10 and not one.intersection(two)
    stabilizer = [g for g in group if set(g[i] for i in t) == set(t)]
    assert len(stabilizer) == 6
    assert sum(all(g[g[i]] == i for i in range(6)) for g in stabilizer) == 4
    print("Twenty balanced triples give two mirror orbits; proper stabilizer D3.")


def test(kind):
    points, spans, complement = local_basis()
    triple_orbits(points)
    t = B(BRACKETS[kind][0]).union(B(BRACKETS[kind][1]))
    O, E, terms = hessians(points, spans, complement, t, kind)
    eig, U = np.linalg.eigh(array(O))
    assert max(abs(eig[:5])) < 0.001 and eig[5] > 10 * max(abs(eig[:5]))
    D = dyadic_matrix(U[:, 5:])
    F = dyadic_matrix(U[:, :5])
    full = dyadic_matrix(U)
    verify_inertia(full.transpose() * full, np.eye(32), 0)
    H = D.transpose() * O * D
    verify_inertia(H, np.eye(27), 0)
    verify_inertia(E, np.linalg.inv(np.linalg.cholesky(array(E)).T), 0)
    X = F - D * H.solve(D.transpose() * O * F)
    G, C = quartic(points, spans, complement, terms, X)
    reduced = G - (C.transpose() * E.solve(C)) / 2
    smooth = symmetric_gram(reduced)
    # The following is zero whenever z_ab=x_a*x_b, even for nonorthogonal x.
    weight = 2000 if kind == "yukawa" else 50
    for ij, (i, j) in enumerate(PAIRS):
        if i == j:
            continue
        ii = PAIRS.index((i, i))
        jj = PAIRS.index((j, j))
        smooth[ij, ij] += weight
        smooth[ii, jj] -= B(weight) / 2
        smooth[jj, ii] -= B(weight) / 2
    # Prove a strictly positive absolute margin uniformly over the whole bracket.
    lower = 800 if kind == "yukawa" else 20
    shifted = smooth - arb_mat(
        [[B(lower if i == j else 0) for j in range(15)] for i in range(15)]
    )
    val, U = np.linalg.eigh(array(shifted))
    assert min(val) > 0
    verify_inertia(shifted, U / np.sqrt(val), 0)
    print(
        kind,
        "relaxed quartic >=",
        lower,
        "times squared norm of the 15 quadratic monomials.",
    )
    alpha, beta = symmetry_coefficients(points, spans, X, smooth)
    beta_lo, beta_hi, minimum_lo, minimum_hi = (
        (6000, 6400, 980, 1020) if kind == "yukawa" else (145, 155, 25, 29)
    )
    assert beta > beta_lo and beta < beta_hi
    minimum = alpha + beta / 6
    assert minimum > minimum_lo and minimum < minimum_hi
    print(
        "alpha", alpha.str(9), "beta", beta.str(9), "minimum", (alpha + beta / 6).str(9)
    )
    return smooth, reduced


if __name__ == "__main__":
    test(sys.argv[1])
