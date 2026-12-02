"""Exact-stencil certificate for Rahil Banthia's frozen spin-half pyrochlore crown.

The positive factor is only a proposal. Its Gram matrix is verified in fixed
point. Float64 matrix products below are exact integer dot products by
Cauchy-Schwarz; the small rounding errors when rescaling into grid units are
explicitly charged to a rigorous row-sum upper bound.
"""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["OMP_NUM_THREADS"] = "4"
import argparse
from itertools import product
from pathlib import Path
import json
import numpy as np
from scipy import sparse
from scipy.linalg import cholesky

HERE = Path(__file__).resolve().parent
I64 = np.int64
DEN = 8192
GRID = 1 << 40
DELTA = 1 << 22  # In GRID units, i.e. 2^-18.
LIMB = 1 << 20
if not __debug__:
    raise RuntimeError("Assertions must be enabled.")


def swap(a, b):
    return (
        np.eye(16, dtype=I64).reshape((2,) * 4 + (16,)).swapaxes(a, b).reshape(16, 16)
    )


def local_ops(t):
    # Integer raw terms have scale 32. X_ab = 4 S_a.S_b.
    I = np.eye(16, dtype=I64)
    P = {(i, j): swap(i, j) for i in range(4) for j in range(i + 1, 4)}
    X = {k: 2 * p - I for k, p in P.items()}
    r = X[0, 1]
    o = X[2, 3]
    a = X[0, 2] + X[0, 3]
    b = X[1, 2] + X[1, 3]
    straight = r @ o
    others = X[0, 2] @ X[1, 3] + X[0, 3] @ X[1, 2]
    q = 32 * (P[0, 1] @ P[2, 3]) - 16 * (P[0, 2] @ P[1, 3] + P[0, 3] @ P[1, 2])
    raw = [
        4 * r,
        8 * (o - r),
        8 * (a + b - 4 * r),
        q,
        8 * (r + a),
        8 * (b + o),
        2 * (straight + others),
        4 * (2 * r - a),
        4 * (2 * o - b),
        2 * straight - others,
    ]
    # The non-unit triplet basis is (uu,ud+du,dd). A singlet is (ud-du).
    outer = np.array(
        [[1, 0, 0], [0, 1, 0], [0, 1, 0], [0, 0, 1]] if t else [[0], [1], [-1], [0]],
        dtype=I64,
    )
    U = np.kron(np.eye(4, dtype=I64), outer)
    norm = np.diag(U.T @ U)[:, None]
    ops = []
    for h in raw:
        num = 2 * U.T @ h @ U
        assert np.all(num % norm == 0)
        op = num // norm
        assert np.array_equal(U @ op, 2 * h @ U)
        ops.append(op)
    return ops  # scale 64


def canonical(m):
    return min(
        tuple(m[(i * sg + b) % 6] for i in range(6)) for sg in (-1, 1) for b in range(6)
    )


class Block:
    def __init__(self, mask):
        self.dims = (2,) * 6 + tuple(3 if a else 1 for a in mask)
        self.strides = np.array(
            [np.prod(self.dims[k + 1 :], dtype=I64) for k in range(12)]
        )
        occ = np.indices(self.dims, dtype="int16").reshape(12, -1).T
        self.occ = occ[occ.sum(axis=1) == 3 + sum(mask)]
        self.states = self.occ @ self.strides
        self.index = np.full(np.prod(self.dims), -1, dtype=I64)
        self.index[self.states] = np.arange(len(self.states))
        self.norm = 1 << (self.occ[:, 6:] == 1).sum(axis=1)
        self.size = len(self.states)

    def embed(self, h, axes):
        ds = tuple(self.dims[k] for k in axes)
        sub = np.ravel_multi_index(self.occ[:, axes].T, ds)
        xx = []
        yy = []
        vv = []
        for a, b in zip(*np.nonzero(h)):
            rows = np.flatnonzero(sub == a)
            jump = (
                np.subtract(np.unravel_index(b, ds), np.unravel_index(a, ds))
                @ self.strides[axes]
            )
            dest = self.index[self.states[rows] + jump]
            assert (dest >= 0).all()
            xx.append(rows)
            yy.append(dest)
            vv.append(np.full(len(rows), h[a, b], dtype=I64))
        if not xx:
            return sparse.csr_matrix((self.size, self.size), dtype=I64)
        return sparse.csr_matrix(
            (np.concatenate(vv), (np.concatenate(xx), np.concatenate(yy))),
            shape=(self.size, self.size),
        )


def row_norm_max(M):
    return int(abs(M).sum(axis=1).max())


def scaled_matrix(mask, w, scale, ratio):
    block = Block(mask)
    H = sparse.csr_matrix((block.size, block.size), dtype=I64)
    layers = [local_ops(0), local_ops(1)]
    assert len(w) == 12 and max(abs(z) for z in w) < scale <= 2**22
    # Each local stencil below has absolute row sum <= 512 (verified); these
    # bounds keep *every* integer sum/product below signed int64 capacity.
    limit = 512
    assert (6 * 4 * 128 * limit + 6 * 9 * 4 * limit**2) * scale * 64 < 2**63
    for i in range(6):
        j = (i + 1) % 6
        k = (i - 1) % 6
        L = [block.embed(h, [i, k, 6 + k]) for h in layers[mask[k]][4:]]
        small = layers[mask[i]]
        R = [block.embed(h, [i, j, 6 + i]) for h in small]
        assert all(row_norm_max(m) <= limit for m in L + R)
        H += 128 * (scale * R[0] + sum((w[a - 1] * R[a] for a in (1, 2, 3)), 0))
        for a in range(3):
            for b in range(3):
                left, right = L[a], R[7 + b]
                right_i, left_b = R[4 + a], L[3 + b]
                H += w[3 + 3 * a + b] * (
                    left @ right + right @ left + right_i @ left_b + left_b @ right_i
                )
    H = H - sparse.eye(block.size, dtype=I64, format="csr") * (ratio * DEN)
    B = H.multiply(block.norm[:, None]).tocsr()
    assert (B - B.T).nnz == 0 and row_norm_max(B) < 2**52
    return B, block.norm


def certify(B, den, integer_gram=False):
    n = B.shape[0]
    assert GRID % den == 0
    factor = GRID // den
    assert row_norm_max(B) * factor < 2**61
    grid = B * factor
    A = grid.toarray().astype(float) / GRID
    A.flat[:: n + 1] -= DELTA / GRID
    proposal = cholesky(A, lower=True, overwrite_a=True, check_finite=True)
    del A
    top = np.rint(proposal * LIMB)
    tail = np.rint((proposal * LIMB - top) * LIMB)
    del proposal
    assert np.isfinite(top).all() and np.isfinite(tail).all()
    # An integer dot product is exactly representable in any summation order
    # when the sum of its absolute products fits in binary64's significand.
    peak = 0
    for f in (top, tail):
        assert n * int(np.max(abs(f))) ** 2 < 2**62
        t = f.astype(I64)
        peak = max(peak, int(np.max(np.sum(t * t, axis=1, dtype=I64))))
        del t
    assert peak < 2**53
    if integer_gram:
        top, tail = top.astype(I64), tail.astype(I64)
    worst = 0
    for start in range(0, n, 192):
        end = min(start + 192, n)
        R = grid[start:end].toarray()
        # Verify the four products of the two exact integer-valued limbs.
        bound = int(np.max(abs(R))) + DELTA + 4 * peak
        assert bound < 2**62
        R[np.arange(end - start), np.arange(start, end)] -= DELTA
        for left, right, shift in [
            (top, top, 0),
            (top, tail, -20),
            (tail, top, -20),
            (tail, tail, -40),
        ]:
            p = left[start:end] @ right.T
            R -= np.rint(np.ldexp(p, shift)).astype(I64)
        assert int(np.max(abs(R))) * n + 3 * n < 2**62
        # The top/top product was already integral on this grid. Each of the
        # other three terms rounded by <=1/2 unit; using three units is safe.
        worst = max(worst, int(np.max(np.sum(abs(R), axis=1))) + 3 * n)
    assert worst < DELTA, (n, worst, DELTA)
    return dict(
        dimension=n,
        gram_absolute_rowsum_grid=worst,
        slack_grid=DELTA - worst,
        largest_integer_dot_bound=peak,
    )
