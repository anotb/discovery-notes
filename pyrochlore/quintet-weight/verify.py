"""A finite-penalty inequality on a star of five pyrochlore tetrahedra."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import math
from fractions import Fraction
from itertools import product
import numpy as np
from scipy import sparse
from scipy.linalg import cholesky

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def star(r):
    # Twice the spin on sites 0..3 (central) and their four external triples.
    spins = [1] * 4 + [3] * r + [1] * (4 - r)
    words = [
        w for w in product(*[range(s + 1) for s in spins]) if sum(w) == sum(spins) // 2
    ]
    ix = {w: i for i, w in enumerate(words)}
    n = len(words)
    norms = np.array(
        [math.prod(math.comb(d, q) for d, q in zip(spins, w)) for w in words],
        dtype=np.int64,
    )
    I = sparse.eye(n, dtype=np.int64, format="csr")

    def radial(i, j):
        col = []
        row = []
        val = []
        a, b = spins[i], spins[j]
        for k, w in enumerate(words):
            u, v = w[i], w[j]
            col.append(k)
            row.append(k)
            val.append((2 * u - a) * (2 * v - b))
            for step in (-1, 1):
                if 0 <= u + step <= a and 0 <= v - step <= b:
                    t = list(w)
                    t[i] += step
                    t[j] -= step
                    col.append(k)
                    row.append(ix[tuple(t)])
                    val.append(
                        2
                        * (
                            (u + 1) * (b - v + 1)
                            if step == 1
                            else (a - u + 1) * (v + 1)
                        )
                    )
        return sparse.csr_matrix((val, (row, col)), shape=(n, n), dtype=np.int64)

    units = [radial(i, i + 4) for i in range(4)]
    V = sum(units)  # four times physical V
    triples = {}
    for i, w in enumerate(words):
        triples.setdefault(w[4:], []).append(i)
    P = sparse.lil_matrix((n, n), dtype=np.int64)
    for ids in triples.values():
        assert len(ids) in [1, 4, 6] and 12 % len(ids) == 0
        for i in ids:
            for j in ids:
                P[i, j] = 12 // len(ids)
    P = P.tocsr()  # 12 times central spin-2 projector
    assert (P @ P - 12 * P).nnz == 0
    outer = 0 * I
    for U in units[:r]:
        Q = U + 5 * I  # eight times outer spin-2 projector
        assert (Q @ Q - 8 * Q).nnz == 0
        outer += Q
    return words, norms, V, P, outer, I


def matrices(r, penalty, lower_num=13, dynamic=None):
    words, norms, V, P, outer, I = star(r)
    # Scale the physical form by 192 and convert it to its symmetric Gram representation.
    if dynamic is None:
        dynamic = penalty
    scaled = (
        48 * V
        + (24 * lower_num) * I
        + penalty * (16 * P + 24 * outer)
        + dynamic * (V @ P @ V)
    )
    A = scaled.multiply(norms[:, None]).tocsr()
    assert (A - A.T).nnz == 0
    return A


def certificate(B, shift=8):
    # A rounded Cholesky factor proposes an integer Gram matrix. The rowsum
    # bound below uses only proven-exact binary64 products of integer limbs.
    n = B.shape[0]
    scale = 2 ** int(max(0, 19 - (int(abs(B).max()).bit_length() + 1) // 2))
    A = B.toarray()
    # In the units of B subtract eight before rounding the factor.
    A[np.diag_indices(n)] -= shift
    F = cholesky(A.astype("float64"), lower=True, check_finite=True)
    # The second limb supplies twelve more bits of precision.
    top = np.rint(F * scale)
    tail = np.rint((F * scale - top) * 4096)
    for limb in (top, tail):
        assert n * int(np.max(abs(limb))) ** 2 < 2**53
    assert (int(max(abs(B.data))) + shift) * scale**2 < 2**60
    peak = 0
    for st in range(0, n, 64):
        end = min(n, st + 64)
        residual = A[st:end, :].astype(np.int64) * scale**2
        for a, b, exp in [
            (top, top, 0),
            (top, tail, -12),
            (tail, top, -12),
            (tail, tail, -24),
        ]:
            prod = a[st:end] @ b.T
            residual -= np.rint(np.ldexp(prod, exp)).astype(np.int64)
        assert n * (int(np.max(abs(residual))) + 3) < 2**62
        peak = max(peak, int(np.max(abs(residual).sum(axis=1))) + 3 * n)
    assert peak < shift * scale**2, (n, peak, scale**2)
    return {"dim": n, "scale": scale, "error": peak, "slack": shift * scale**2 - peak}


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--output", help="Optional path for a JSON record")
    args = ap.parse_args()
    from pathlib import Path
    import json

    rows = []
    for r in range(5):
        B = matrices(r, 1024, 13, 16)
        row = {"num_outer_quartets": r, **certificate(B)}
        rows.append(row)
        print(row, flush=True)
    # If q <= 1/10^7, the bound on the compensating terms is too small
    # even at the largest admissible trial energy written below.
    assert 3162**2 < 10**7
    U = Fraction(-47121610, 10**8)
    margin = -4 * U - Fraction(13, 8) - Fraction(5320, 10**7) - Fraction(776, 3162)
    assert margin > 0
    print("q > 1 in 10,000,000; rational separation margin", margin)
    if args.output:
        Path(args.output).write_text(
            json.dumps({"sectors": rows, "margin": str(margin)}, indent=2) + "\n"
        )
