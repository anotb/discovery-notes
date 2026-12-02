"""Independent integer spin-ladder reduction for the pyrochlore tetrahedron star."""

import argparse
import json
import os
from fractions import Fraction
from itertools import combinations, product
from math import comb, prod
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from scipy import sparse
from scipy.linalg import cholesky


def blocks(quartets):
    # A product basis of unnormalized Dicke vectors. The E representation need
    # not be coordinate-symmetric; it is self-adjoint in the Gram metric g.
    n = (1,) * 4 + (3,) * quartets + (1,) * (4 - quartets)
    levels = [v for v in product(*(range(i + 1) for i in n)) if 2 * sum(v) == sum(n)]
    ids = {v: i for i, v in enumerate(levels)}
    g = np.array([prod(comb(m, k) for m, k in zip(n, v)) for v in levels])
    dim = len(levels)
    eye = sparse.eye(dim, dtype=np.int64, format="csr")

    def exchange(a, b):
        rr = []
        cc = []
        vv = []
        for j, v in enumerate(levels):
            rr.append(j)
            cc.append(j)
            vv.append((2 * v[a] - n[a]) * (2 * v[b] - n[b]))
            for u, d in ((a, b), (b, a)):
                if v[u] < n[u] and v[d] > 0:
                    w = list(v)
                    w[u] += 1
                    w[d] -= 1
                    rr.append(ids[tuple(w)])
                    cc.append(j)
                    vv.append(2 * (v[u] + 1) * (n[d] - v[d] + 1))
        return sparse.csr_matrix((vv, (rr, cc)), shape=(dim, dim), dtype=np.int64)

    radial = [exchange(a, a + 4) for a in range(4)]
    W = sum(radial, 0 * eye)
    # On the central four spins Q = 2 S^2 has spectrum 0,4,12.
    q = 6 * eye + sum((exchange(a, b) for a, b in combinations(range(4), 2)), 0 * eye)
    # L=12 P_center = Q(Q-4)/8
    l = q @ (q - 4 * eye)
    assert not np.any(l.data % 8)
    l.data //= 8
    assert (l @ l - 12 * l).nnz == 0
    op = sum(
        (3 * (radial[i] + 5 * eye) for i in range(quartets)), 0 * eye
    )  # 24 Σ P_outer
    D = sparse.diags(g, dtype=np.int64)
    assert (D @ W - W.T @ D).nnz == 0 and (D @ l - l.T @ D).nnz == 0
    return eye, g, W, l, op


def coercive(eye, g, W, l, op, alpha=256, beta=256, shift=7):
    # 2304 [(W+shift)/4 + alpha Σ P + beta [V,P]^dagger [V,P]], V=W/4.
    u = W @ l - l @ W
    off = Fraction(shift) * 576
    assert off.denominator == 1
    B = 576 * W + int(off) * eye + alpha * 96 * (2 * l + op) - beta * (u @ u)
    return (sparse.diags(g, dtype=np.int64) @ B).tocsr()


def positive(B, shift):
    assert B.dtype == np.int64 and (B - B.T).nnz == 0
    dense = B.toarray()
    n = len(dense)
    denom = 2**14
    multiplier = denom**2
    lower = cholesky(dense - shift * np.eye(n), lower=True)
    L = np.rint(denom * lower).astype(np.int64)
    # Cauchy bounds the sum of absolute products in every integer dot product.
    gram_bound = max(sum(int(x) ** 2 for x in row) for row in L)
    assert multiplier * (int(abs(dense).max()) + shift) + gram_bound < 2**62
    residual = dense * multiplier - L @ L.T
    residual.flat[:: n + 1] -= shift * multiplier
    assert n * int(abs(residual).max()) < 2**62
    max_error = int(abs(residual).sum(axis=1).max())
    assert max_error < shift * multiplier
    return {
        "dimension": n,
        "integer_gram_bound": gram_bound,
        "grid": multiplier,
        "certified_shift": shift,
        "max_residual": max_error,
    }


def check():
    alpha, beta, c = 800, 18, Fraction(97, 64)
    sectors = []
    for r, shift in enumerate((32, 24, 32, 4096, 8192)):
        eye, g, W, l, op = blocks(r)
        B = coercive(eye, g, W, l, op, alpha, beta, 4 * c)
        rec = positive(B, shift)
        sectors.append(dict(outer_quartets=r, **rec))
        print("positive", r, rec["dimension"], flush=True)
    order = 9
    C = 6 * prod(18 + 5 * j for j in range(1, order))
    p = Fraction(5, 10**6)
    upper = Fraction("-0.47121610")
    gap = -4 * upper - c - 5 * alpha * p
    assert gap > 0 and gap**order > beta**order * p ** (order - 1) * C**2
    print("Mean tetrahedron quintet probability exceeds", p)
    return {
        "degree": order,
        "nested_commutator_norm_bound": C,
        "upper_energy_per_spin": str(upper),
        "quintet_strict_lower": str(p),
        "local_constant": str(c),
        "static_penalty": alpha,
        "dynamic_penalty": beta,
        "sectors": sectors,
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    args = argparse.ArgumentParser()
    args.add_argument("--output", type=Path)
    destination = args.parse_args().output
    receipt = check()
    if destination:
        destination.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
