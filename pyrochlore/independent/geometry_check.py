"""Audit the crown cover using the diamond graph, and null operators on seven uncoupled spins."""

from collections import Counter, defaultdict
from itertools import combinations
import json
from pathlib import Path

import numpy as np


def cover(L):
    shifts = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    adj = defaultdict(list)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                a = (0, x, y, z)
                for c, (dx, dy, dz) in enumerate(shifts):
                    b = (1, (x + dx) % L, (y + dy) % L, (z + dz) % L)
                    adj[a].append((b, c))
                    adj[b].append((a, c))
    tetra = defaultdict(Counter)
    hourglass = defaultdict(Counter)
    n_loops = 0

    def visit(cycle, colors):
        nonlocal n_loops
        for v, col in adj[cycle[-1]]:
            if len(cycle) == 6:
                if v != cycle[0] or cycle[1] >= cycle[-1]:
                    continue
                c = colors + [col]
                assert c[:3] == c[3:] and len(set(c[:3])) == 3
                for j in range(6):
                    a, b = cycle[j], cycle[(j + 1) % 6]
                    left, right = c[(j - 1) % 6], c[(j + 1) % 6]
                    tetra[a][tuple(sorted((left, c[j])))] += 1
                    if a[0]:
                        a, b = b, a
                        left, right = right, left
                    hourglass[a, b][left, right] += 1
                n_loops += 1
            elif v > cycle[0] and v not in cycle:
                visit(cycle + [v], colors + [col])

    for v in adj:
        visit([v], [])
    spins = 4 * L**3
    assert n_loops == spins and len(hourglass) == spins and len(tetra) == spins // 2
    for ct in tetra.values():
        assert set(ct) == set(combinations(range(4), 2)) and set(ct.values()) == {2}
    for (a, b), ct in hourglass.items():
        central = next(c for v, c in adj[a] if v == b)
        assert set(ct) == {
            (p, q) for p in range(4) for q in range(4) if len({p, q, central}) == 3
        }
        assert set(ct.values()) == {1}
    return {
        "period": L,
        "crown_count": n_loops,
        "sites": spins,
        "tetrahedra": len(tetra),
    }


def swap(i, j, n=7):
    bits = np.arange(2**n)
    delta = ((bits >> (n - 1 - i)) ^ (bits >> (n - 1 - j))) & 1
    dest = bits ^ (delta << (n - 1 - i)) ^ (delta << (n - 1 - j))
    matrix = np.zeros((2**n, 2**n), dtype=np.int64)
    matrix[dest, bits] = 1
    return matrix


def tetra_terms(sites):
    c, p, u, v = sites
    eye = np.eye(128, dtype=np.int64)
    S = lambda i, j: 2 * swap(i, j) - eye  # four times the spin-dot product
    cp, cu, cv, pu, pv, uv = [
        S(i, j) for i, j in [(c, p), (c, u), (c, v), (p, u), (p, v), (u, v)]
    ]
    direct = cp @ uv
    crossed = cu @ pv + cv @ pu
    even = [8 * (cp + cu + cv), 8 * (pu + pv + uv), 2 * (direct + crossed)]
    odd = [4 * (2 * cp - cu - cv), 4 * (2 * uv - pu - pv), 2 * direct - crossed]
    return even, odd  # Each matrix is 32 times the term defined in the notebook.


def tetra_core(sites):
    c, p, u, v = sites
    Id = np.eye(128, dtype=np.int64)
    S = lambda a, b: 8 * (2 * swap(a, b) - Id)
    ring = S(c, p)
    quartic = 32 * swap(c, p) @ swap(u, v) - 16 * (
        swap(c, u) @ swap(p, v) + swap(c, v) @ swap(p, u)
    )
    return [
        ring,
        S(u, v) - ring,
        S(c, u) + S(c, v) + S(p, u) + S(p, v) - 4 * ring,
        quartic,
    ]


def vector_terms(left, right):
    """Return 16 terms with fixed even side L, selected neighbor on R. Scale is 32768."""
    ident = np.eye(128, dtype=np.int64)
    A = [32 * ident, *tetra_terms(left)[0]]
    B = [32 * ident, *tetra_terms(right)[0]]
    K = 0
    for u in left[1:]:
        for t, v in zip((2, -1, -1), right[1:]):
            K += t * (2 * swap(u, v) - ident)
    result = []
    for a in A:
        for b in B:
            inner = b @ K + K @ b
            result.append(a @ inner + inner @ a)
    return result


def exact_nulls():
    # All six choices of a ring bond on a fixed tetrahedron.
    charge = [0, 0, 0]
    for p in combinations(range(4), 2):
        core = tetra_core([*p, *sorted(set(range(4)) - set(p))])
        for j in range(3):
            charge[j] += core[1 + j]
    assert all(not np.any(a) for a in charge)
    # Six distinct turn pairs occur around each central diamond edge.
    L, R = [1, 2, 3], [4, 5, 6]
    fields = lambda tri: [tetra_terms([0, p, *(u for u in tri if u != p)]) for p in tri]
    sides = [fields(L), fields(R)]
    for field in sides:
        for k in range(3):
            assert all(np.array_equal(field[0][0][k], a[0][k]) for a in field)
            assert not np.any(sum(a[1][k] for a in field))
    for i in range(3):
        for j in range(3):
            residue = np.zeros((128, 128), dtype=np.int64)
            for a in range(3):
                for b in range(3):
                    if a == b:
                        continue
                    A, B = sides[0][a], sides[1][b]
                    product = A[0][i] @ B[1][j] + B[0][i] @ A[1][j]
                    residue += product + product.T
            assert not np.any(residue)

    vector_sums = [0] * 16
    for b in R:
        right = [0, b, *(r for r in R if r != b)]
        for k, v in enumerate(vector_terms([0, *L], right)):
            vector_sums[k] += v
    assert all(not np.any(val) for val in vector_sums)


if not __debug__:
    raise RuntimeError("Enable assertions to verify the construction.")


if __name__ == "__main__":
    checks = [cover(L) for L in [4, 5]]
    exact_nulls()
    print(json.dumps({"covers": checks, "zero_integer_matrices": 28}, indent=2))
