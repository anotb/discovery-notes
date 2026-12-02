"""Exact Gauss and Lobatto stiffness matrices via polynomial quotient arithmetic."""

from fractions import Fraction as F
from itertools import product
from flint import arb, ctx, fmpq, fmpq_mat


def rational(a):
    a = F(a)
    return fmpq(a.numerator, a.denominator)


def node_polynomial(n, rule):
    if n < 1 or rule not in ("gauss", "lobatto") or (rule == "lobatto" and n < 2):
        raise ValueError("Gauss needs n >= 1; Lobatto needs n >= 2.")
    p = [F(1)]
    previous = [F(0)]
    for j in range(1, n + (rule == "gauss")):
        old = p
        p = [F(0)] + [c * F(2 * j - 1, j) for c in old]
        for i, c in enumerate(previous):
            p[i] -= F(j - 1, j) * c
        previous = old
    if rule == "lobatto":
        deriv = [i * p[i] for i in range(1, len(p))]
        p = [F(0), F(0)] + deriv
        for i, c in enumerate(deriv):
            p[i] -= c
    return [c / p[-1] for c in p]


def quotient(n, rule):
    # Multiplication by u or v on the basis u**i v**j, 0<=i,j<n.
    g = node_polynomial(n, rule)
    U = fmpq_mat(n * n, n * n)
    V = fmpq_mat(n * n, n * n)
    I = fmpq_mat(n * n, n * n)
    for i, j in product(range(n), repeat=2):
        col = n * i + j
        I[col, col] = 1
        if i + 1 < n:
            U[col + n, col] = 1
        else:
            for k in range(n):
                U[k * n + j, col] = -rational(g[k])
        if j + 1 < n:
            V[col + 1, col] = 1
        else:
            for k in range(n):
                V[i * n + k, col] = -rational(g[k])
    assert U * V == V * U
    basis = [I, U, V, U * V]
    moments = fmpq_mat(
        [
            [
                rational(F(4, (i + 1) * (j + 1))) if not (i % 2 or j % 2) else 0
                for i, j in product(range(n), repeat=2)
            ]
        ]
    )
    return basis, moments


CORNERS = ((-1, -1), (1, -1), (1, 1), (-1, 1))


def geometry_node(vertices, u, v):
    def mean(values, coeff):
        return [sum(c * x[j] for c, x in zip(coeff, values)) for j in range(3)]

    def cross(x, y):
        return tuple(
            x[(i + 1) % 3] * y[(i + 2) % 3] - x[(i + 2) % 3] * y[(i + 1) % 3]
            for i in range(3)
        )

    shapes = [F((1 + a * u) * (1 + b * v), 4) for a, b in CORNERS]
    ds = [F(a * (1 + b * v), 4) for a, b in CORNERS]
    dt = [F(b * (1 + a * u), 4) for a, b in CORNERS]
    rel = [[p[j] - vertices[4][j] for j in range(3)] for p in vertices[:4]]
    B = mean(rel, shapes)
    Bu = mean(rel, ds)
    Bv = mean(rel, dt)
    cof = [cross(Bv, B), cross(B, Bu), cross(Bu, Bv)]
    D = sum(B[j] * cof[2][j] for j in range(3))
    W = [mean(cof, [ds[i], dt[i], shapes[i]]) for i in range(4)]
    W.append([-x for x in cof[2]])
    return D, W


def stiffness(vertices, material, n, rule):
    if len(vertices) != 5:
        raise ValueError("Expected four cyclic base vertices followed by the apex")
    basis, moments = quotient(n, rule)
    geom = [geometry_node(vertices, u, v) for u, v in CORNERS]
    D = [v[0] for v in geom]
    sign = 1 if min(D) > 0 else -1 if max(D) < 0 else 0
    if not sign:
        raise ValueError("Jacobian changes sign or vanishes")
    zero = fmpq_mat(n * n, n * n)

    def operator(corners):
        a, b, c, d = corners
        coefficients = [a + b + c + d, -a + b + c - d, -a - b + c + d, a - b + c - d]
        return sum(
            (rational(co * F(sign, 4)) * mat for co, mat in zip(coefficients, basis)),
            zero,
        )

    geom_matrix = operator(D)
    # Each component of det(J) grad(N_i) is a multi-affine determinant.
    grad = [[operator([x[1][i][j] for x in geom]) for j in range(3)] for i in range(5)]
    blocks = []
    for j in range(3):
        rhs = fmpq_mat([[grad[i][j][k, 0] for i in range(5)] for k in range(n * n)])
        blocks.append(geom_matrix.solve(rhs))
    K = fmpq_mat(5, 5)
    for i in range(5):
        row = fmpq_mat(1, 5)
        for a, b in product(range(3), repeat=2):
            row += rational(material[a][b]) * (moments * grad[i][a]) * blocks[b]
        for j in range(5):
            K[i, j] = row[0, j] / 3
    assert K == K.transpose()
    return K


def action(A, x):
    x = fmpq_mat([[rational(t)] for t in x])
    return (x.transpose() * A * x)[0, 0]


def family(gamma):
    return [(u, v, 1 + gamma * u * v) for u, v in CORNERS] + [(0, 0, 0)]


def check():
    eye = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    saddle = [1, -1, 1, -1, 0]
    gamma = F(9, 10)
    pts = family(gamma)
    spectral = sum(
        gamma ** (2 * j) * (F(2, (2 * j + 1) * (2 * j + 3)) + F(1, (2 * j + 3) ** 2))
        for j in range(100)
    )
    exact_lo = F(4, 3) * spectral
    exact_hi = exact_lo + F(4, 3) * gamma**200 * (F(2, 201 * 203) + F(1, 203**2)) / (
        1 - gamma**2
    )
    numerical = []
    for n in range(2, 7):
        L = action(stiffness(pts, eye, n, "gauss"), saddle)
        U = action(stiffness(pts, eye, n, "lobatto"), saddle)
        assert L < rational(exact_lo) < rational(exact_hi) < U
        if n == 2:
            assert L == rational(F(28, 27) / (1 - gamma**2 / 9))
        numerical.append((n, float(L), float(U)))
    print("Warp 9/10, independent series energy:", float(exact_lo))
    for n, L, U in numerical:
        print(f"{n} x {n}: {L:.12f} <= energy <= {U:.12f}")

    taper = F(99, 100)
    trapezoid = [(u * (1 + taper * v), v, 1) for u, v in CORNERS] + [(0, 0, 0)]
    G = action(stiffness(trapezoid, eye, 2, "gauss"), saddle)
    ctx.prec = 112
    t = arb(rational(taper))
    energy = (1 + 4 / t**2) * ((1 + t) / (1 - t)).log() / t - 8 / t**2
    energy *= arb(2) / 9
    loss = 1 - arb(G) / energy
    assert loss > arb(rational(F(635, 1000))) and loss < arb(rational(F(636, 1000)))
    print(
        "Planar trapezoid at 99/100: 2 x 2 Gauss energy",
        float(G),
        "relative shortfall",
        loss.str(12),
    )

    arbitrary = [(-3, -2, 4), (4, -2, 3), (2, 3, 7), (-1, 3, 2), (1, 0, -1)]
    tensor = [[3, -1, 1], [-1, 4, 1], [1, 1, 2]]
    fields = fmpq_mat([[1, *p] for p in arbitrary])
    assert fields.rank() == 4
    old_low = stiffness(arbitrary, tensor, 1, "gauss")
    old_high = None
    for n in range(2, 7):
        lower = stiffness(arbitrary, tensor, n, "gauss")
        upper = stiffness(arbitrary, tensor, n, "lobatto")
        increments = [lower - old_low, upper - lower]
        if old_high is not None:
            increments.append(old_high - upper)
        for M in increments:
            assert M == M.transpose() and M * fields == fmpq_mat(5, 4)
            assert M.rank() == 1 and sum(M[j, j] for j in range(5)) > 0
        old_low, old_high = lower, upper
    reflected = [arbitrary[i] for i in (0, 3, 2, 1, 4)]
    perm = (0, 3, 2, 1, 4)
    reverse = stiffness(reflected, tensor, 3, "gauss")
    forward = stiffness(arbitrary, tensor, 3, "gauss")
    assert all(
        reverse[i, j] == forward[perm[i], perm[j]]
        for i, j in product(range(5), repeat=2)
    )
    print(
        "Anisotropic nonplanar cell: all increments have exactly rank one, are PSD and vanish on all affine fields."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check()
