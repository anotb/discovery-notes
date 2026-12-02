"""Check the infinite periodic crisscross of paired hexagons by a conventional period."""

import json
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

HERE = Path(__file__).resolve().parent
D = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])


def hexagon(triple, base):
    u, v, w = triple
    a = np.array(base)
    b = a + D[u] - D[v]
    c = a + D[w] - D[v]
    return [(a, u), (b, v), (b, w), (c, u), (c, v), (a, w)]


def repeated_pairs(spec, L):
    def endpoints(s, t):
        q, k = s
        return [tuple((q + t) % L), tuple((q + D[k] + t) % L)]

    shifts = [
        s
        for s in product(range(L), repeat=3)
        if (s[1] + s[2]) % 3 == s[2] % 2 == s[0] % 2 == 0
    ]
    assert len(shifts) == L**3 // 12
    covered = set()
    patterns = []
    for a, b, offset in spec["pairs"]:
        x = hexagon(*spec["hexagons"][a])
        y = hexagon(*spec["hexagons"][b])
        block = x + [(q + offset, k) for q, k in y]
        for shift in shifts:
            vertices = [endpoints(s, shift) for s in block]
            ids = set(tuple(e) for e in vertices)
            assert len(ids) == 12 and ids.isdisjoint(covered)
            covered.update(ids)
            bonds = [
                (i, j)
                for i, j in combinations(range(12), 2)
                if vertices[i][0] == vertices[j][0] or vertices[i][1] == vertices[j][1]
            ]
            assert len(bonds) == 16
            patterns.append(tuple(sorted(bonds)))
    assert len(covered) == 4 * L**3
    return patterns


def trial(bonds):
    states = np.array([s for s in range(2**12) if s.bit_count() == 6])
    idx = np.full(2**12, -1, dtype=np.int64)
    idx[states] = np.arange(len(states))
    H = sparse.csr_matrix((len(states), len(states)), dtype=np.int64)
    diagonal = np.zeros(len(states), dtype=np.int64)
    for a, b in bonds:
        diff = ((states >> a) ^ (states >> b)) & 1
        diagonal += 1 - 2 * diff
        si = np.flatnonzero(diff)
        sj = idx[states[si] ^ ((1 << a) + (1 << b))]
        H += sparse.coo_matrix((np.full(len(si), 2), (sj, si)), shape=H.shape).tocsr()
    H += sparse.diags(diagonal, format="csr", dtype=np.int64)
    assert not (H - H.T).nnz
    val, v = eigsh(
        H.astype(float),
        which="SA",
        k=1,
        tol=1e-11,
        v0=np.random.default_rng(1549).normal(size=len(states)),
    )
    perm = idx[states ^ 4095]
    z = np.rint(100000 * (v[:, 0] + v[perm, 0])).astype(np.int64)
    assert np.array_equal(z, z[perm]) and z.any()
    assert int(abs(H).sum(axis=1).max()) * int(np.max(abs(z))) ** 2 * len(z) < 2**61
    return Fraction(int(z @ (H @ z)), 48 * int(z @ z))


def main():
    spec = json.loads((HERE / "tiling.json").read_bytes())
    logs = {}
    for L in (6, 12):
        blocks = repeated_pairs(spec, L)
        for p in set(blocks):
            if p not in logs:
                logs[p] = trial(p)
        mean = sum(logs[p] for p in blocks) / len(blocks)
        assert mean < Fraction(-47121, 100000)
        print(
            L,
            "cell period;",
            len(blocks),
            "zero-local-moment blocks;",
            float(mean),
            "J per spin",
        )
    print("Tiling proves e/J < -47121/100000")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    main()
