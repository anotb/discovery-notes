"""Integer fused-basis construction for the vector-valued hourglass contrasts."""

from itertools import product
import numpy as np
from scipy import sparse
from crown_matrix import Block, local_ops, row_norm_max, scaled_matrix, DEN, GRID

VECTOR_DEN = 1 << 17


def exchange(d1, d2):
    """4 S.S on two spin-zero, spin-half or spin-one sites in unnormalized bases."""

    def spin(d):
        z = np.diag(np.arange(d - 1, -d, -2, dtype=np.int64))
        plus = np.diag(np.arange(d - 1, 0, -1, dtype=np.int64), k=1)
        minus = np.diag(np.arange(1, d, dtype=np.int64), k=-1)
        return z, plus, minus

    az, ap, am = spin(d1)
    bz, bp, bm = spin(d2)
    mat = np.kron(az, bz) + 2 * (np.kron(ap, bm) + np.kron(am, bp))
    wa = [1, 2, 1] if d1 == 3 else [1] * d1
    wb = [1, 2, 1] if d2 == 3 else [1] * d2
    gram = np.kron(wa, wb)
    assert np.array_equal(mat * gram[:, None], mat.T * gram[None, :])
    return mat


def int_product(A, B):
    assert row_norm_max(A) * row_norm_max(B) < 2**61
    return A @ B


def anticom(A, B):
    assert 2 * row_norm_max(A) * row_norm_max(B) < 2**61
    return int_product(A, B) + int_product(B, A)


def vec_ops(mask):
    block = Block(mask)
    H = [sparse.csr_matrix((block.size, block.size), dtype=np.int64) for _ in range(16)]
    source = {t: local_ops(t)[4:7] for t in (0, 1)}
    cache = {}

    def pair(x, y):
        a, b = sorted((x, y))
        if (a, b) not in cache:
            cache[a, b] = block.embed(exchange(block.dims[a], block.dims[b]), [a, b])
        return cache[a, b]

    for i in range(6):
        j = (i + 1) % 6
        k = (i - 1) % 6
        halves = [[k, 6 + k], [j, 6 + i]]
        local = []
        for rr, oo in halves:
            local.append([block.embed(m, [i, rr, oo]) for m in source[mask[oo - 6]]])
        for side in (0, 1):
            (p, q), (r, s) = halves[side], halves[1 - side]
            A, B = local[side], local[1 - side]
            K = 2 * (pair(p, r) + pair(q, r)) - (pair(p, s) + pair(q, s))
            assert row_norm_max(K) < 256
            for b in range(4):
                inside = K if b == 0 else anticom(B[b - 1], K)
                for a in range(4):
                    term = inside if a == 0 else anticom(A[a - 1], inside)
                    multiplier = 128 ** (int(a == 0) + int(b == 0))
                    v = 4 * a + b
                    assert row_norm_max(H[v]) + row_norm_max(term) * multiplier < 2**60
                    H[v] = H[v] + multiplier * term
    return H


def vector_gram(mask, w, scale, target):
    B, norm = scaled_matrix(mask, w[:12], scale, target)
    B = B * (VECTOR_DEN // DEN)
    ops = vec_ops(mask)
    for c, h in zip(w[12:28], ops, strict=True):
        g = h.multiply(norm[:, None]).tocsr()
        assert (g - g.T).nnz == 0
        assert row_norm_max(B) + abs(c) * row_norm_max(g) < 2**62
        B = B + c * g
    return B, norm
