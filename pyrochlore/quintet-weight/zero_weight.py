"""Integer nullspace and inertia test for the exact zero-quintet energy."""

from fractions import Fraction
from functools import reduce
from itertools import product
from math import comb, gcd, lcm
import numpy as np
from verify import star


def null_basis(rows, n):
    """Rational row echelon form followed by exact integer back substitution."""
    pivots = {}
    for row in rows:
        row = list(map(int, row))
        for i in sorted(pivots):
            if row[i]:
                p = pivots[i]
                row = [p[i] * a - row[i] * b for a, b in zip(row, p)]
                g = reduce(gcd, row, 0) or 1
                row = [a // g for a in row]
        i = next((i for i, a in enumerate(row) if a), None)
        if i is not None:
            pivots[i] = row
    basis = []
    for j in sorted(set(range(n)) - pivots.keys()):
        x = [Fraction(int(i == j)) for i in range(n)]
        for i in sorted(pivots, reverse=True):
            row = pivots[i]
            x[i] = -sum(a * b for a, b in zip(row[i + 1 :], x[i + 1 :])) / row[i]
        den = lcm(*(x0.denominator for x0 in x))
        basis.append([int(v * den) for v in x])
    return np.array(basis, dtype=object).reshape((-1, n)).T


def inertia(a):
    """Symmetric fraction-free Schur elimination; accepts positive pivots or a zero row."""
    a = np.asarray(a, dtype=object)
    n = len(a)
    prev = 1
    pos = 0
    for _ in range(n):
        d = a[0, 0]
        if not d:
            assert not np.any(a[0, :]) and not np.any(a[:, 0])
            a = a[1:, 1:]
            continue
        assert d > 0
        A = d * a[1:, 1:] - np.outer(a[1:, 0], a[0, 1:])
        assert np.all(A % prev == 0)
        a = A // prev
        prev = d
        pos += 1
    return (pos, n - pos)


def run(r):
    words, norms, V, P, outer, I = star(r)
    n = len(words)
    index = {w: i for i, w in enumerate(words)}
    low = [[(a, b, 1)] for a, b in product(range(2), repeat=2)]
    # For spin-3/2 external triples, retain only the three radial-pair spin-one
    # states. The two components at each magnetic number have the following
    # integer amplitudes in the unnormalized Dicke basis.
    high = [[(0, m, comb(3, m - 1)), (1, m - 1, -comb(3, m))] for m in (1, 2, 3)]
    columns = []
    for arms in product(*([high] * r + [low] * (4 - r))):
        if sum(a[0][0] + a[0][1] for a in arms) != 4 + r:
            continue
        col = [0] * n
        for variants in product(*arms):
            x, y, values = zip(*variants)
            col[index[x + y]] = int(np.prod(values))
        columns.append(col)
    B = np.array(columns, dtype=np.int64).T
    assert not np.any(outer @ B)
    assert np.all(np.count_nonzero(B, axis=1) <= 1) and np.all(
        np.max(abs(B), axis=0) > 0
    )
    constraints = np.vstack((P @ B, P @ (V @ B)))
    rows = np.unique(constraints, axis=0)
    K = null_basis(rows, B.shape[1])
    assert not np.any(rows.astype(object) @ K)
    expected = [40, 12, 0, 0, 0]
    assert K.shape[1] == expected[r]
    # Use Python arbitrary-precision integers for the rational kernel and its Gram matrices.
    X = B.astype(object) @ K
    shifted = V.toarray().astype(object) + 6 * np.eye(n, dtype=int).astype(object)
    D = X.T @ (norms[:, None] * (shifted @ X))
    assert np.array_equal(D, D.T)
    spectrum = inertia(D)
    assert spectrum == [(40, 0), (7, 5), (0, 0), (0, 0), (0, 0)][r]
    return {
        "outer_quartets": r,
        "outer_safe_dimension": B.shape[1],
        "kernel_dimension": len(D),
        "positive_pivots": spectrum[0],
        "zero_pivots": spectrum[1],
    }


if __name__ == "__main__":
    for r in range(5):
        print(run(r), flush=True)
