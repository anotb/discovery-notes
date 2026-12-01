"""Check the common mass/diffusion function space and all exact cubature moments."""

from itertools import combinations_with_replacement, product
from pathlib import Path
import csv
import sympy as s


def zero(v):
    return s.radsimp(s.expand(v)) == 0 or s.simplify(v) == 0


def main():
    t, u, v = s.symbols("t u v")
    a, b, tau = (
        s.sqrt(s.Rational(2, 3)),
        s.sqrt(s.Rational(2, 9)),
        s.sqrt(s.Rational(3, 5)),
    )
    low = s.Rational(1, 10)
    mean = 3 * (1 - tau)
    high = s.radsimp((s.Rational(3, 5) - low * mean) / (mean - low))
    fraction = s.radsimp((mean - low) / (high - low))
    assert 0 < low < mean < high < 1 and 0 < fraction < 1
    nodes = [
        (tau, i, j, s.Rational(3, 16)) for i, j in [(a, b), (-b, a), (-a, -b), (b, -a)]
    ]
    nodes += [(low, 0, 0, (1 - fraction) / 4), (high, 0, 0, fraction / 4)]
    assert all(
        0 < k < 1 and abs(i) < 1 and abs(j) < 1 and w > 0 for k, i, j, w in nodes
    )
    assert len(set((k, i, j) for k, i, j, _ in nodes)) == 6
    # From x=tu, y=tv, z=1-t. Derivatives are in physical reference coordinates.
    basis = [s.Integer(1), t, t * u, t * v, t * u * v]
    gradient = lambda f: (
        s.cancel(s.diff(f, u) / t),
        s.cancel(s.diff(f, v) / t),
        s.cancel(-s.diff(f, t) + (u * s.diff(f, u) + v * s.diff(f, v)) / t),
    )
    grad = list(map(gradient, basis))
    mass = [basis[i] * basis[j] for i, j in combinations_with_replacement(range(5), 2)]
    stiff = []
    for i, j in combinations_with_replacement(range(5), 2):
        for p, q in combinations_with_replacement(range(3), 2):
            val = grad[i][p] * grad[j][q]
            if p != q:
                val += grad[i][q] * grad[j][p]
            stiff.append(val)
    target = sorted(
        {(k, i, j) for k in (0, 2) for i, j in product(range(3), repeat=2)}
        | {(1, i, j) for i, j in product(range(2), repeat=2)}
    )

    def coefficient_rank(polys, expected):
        rows = [s.Poly(f, t, u, v).as_dict() for f in polys]
        assert set().union(*(r.keys() for r in rows)) == set(expected)
        return s.Matrix([[r.get(index, 0) for index in expected] for r in rows]).rank()

    assert coefficient_rank(mass + stiff, target) == 22
    exact = lambda k, i, j: (
        0 if i % 2 or j % 2 else s.Rational(3, (k + 3) * (i + 1) * (j + 1))
    )
    integrate = lambda k, i, j: sum(
        w * ti**k * ui**i * vi**j for ti, ui, vi, w in nodes
    )
    for k, i, j in target:
        assert zero(integrate(k, i, j) - exact(k, i, j)), (k, i, j)
    # Seven nodes retain all eight square symmetries if a negative weight is allowed.
    d = tau - s.Rational(3, 4)
    signed = [
        (tau, i / s.sqrt(3), j / s.sqrt(3), s.Rational(1, 4))
        for i, j in product((-1, 1), repeat=2)
    ]
    signed.extend(
        [
            (s.Rational(1, 4), 0, 0, 10 * d),
            (s.Rational(1, 2), 0, 0, -16 * d),
            (s.Rational(3, 4), 0, 0, 6 * d),
        ]
    )
    for k, i, j in target:
        assert zero(
            sum(w * ti**k * ui**i * vi**j for ti, ui, vi, w in signed) - exact(k, i, j)
        )
    assert sum(1 for *_, w in signed if w < 0) == 1
    heterogeneous = sorted((k, i, j) for k, i, j in product(range(3), repeat=3))
    assert coefficient_rank(mass + stiff + [t * f for f in stiff], heterogeneous) == 27
    # The eight reference functions and their Gram matrix for the variable-material lower bound.
    exps = list(product(range(2), repeat=3))
    gram = s.Matrix(
        [[exact(*(x + y for x, y in zip(f, g))) for g in exps] for f in exps]
    )
    assert gram.rank() == 8 and gram.det() > 0
    assert not zero(integrate(1, 2, 0) - exact(1, 2, 0))
    with Path(__file__).with_name("nodes.csv").open(newline="") as f:
        numeric = list(csv.DictReader(f))
    assert len(numeric) == 6
    for (ti, ui, vi, w), row in zip(nodes, numeric):
        for name, term in zip(
            ("x", "y", "z", "weight"), (ti * ui, ti * vi, 1 - ti, 4 * w / 3)
        ):
            assert abs(float(term) - float(row[name])) < 3e-15
    print(
        "All 22 common mass/stiffness moments are exact. The nodal-matrix integrands span all 22."
    )
    print(
        "The fully square-symmetric seven-point rule also passes, with one negative weight."
    )
    print(
        "Height-dependent conductivity spans 27 moments with the mass matrix; its Gram lower bound is 8."
    )


if __name__ == "__main__":
    main()
