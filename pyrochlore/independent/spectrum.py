"""Build and diagonalize the crown from physical seven-spin product matrices.

This construction does not read the search's matrices. It accepts only twelve
integer coefficients. Its sparse eigenvalues are independent numerical checks.
"""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import argparse
from collections import Counter, defaultdict
from itertools import product
from math import comb
from pathlib import Path
import json

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.linalg import eigsh
from geometry_check import tetra_core, tetra_terms, vector_terms

HERE = Path(__file__).resolve().parent


def local_hamiltonian(q, den):
    # Physical site order: shared ring spin; preceding and following ring spins;
    # two exterior spectators on the preceding and following tetrahedron.
    left = [0, 1, 3, 4]
    right = [0, 2, 5, 6]
    assert len(q) in (12, 28, 29) and max(abs(x) for x in q) < 2**24 and den <= 2**24
    prior_weight = q[28] if len(q) == 29 else 0
    H = np.zeros((128, 128), dtype=np.int64)
    for sites in [left, right]:
        ring, N1, N2, Q = tetra_core(sites)
        H += 32 * ((den - prior_weight) * ring + 2 * (q[0] * N1 + q[1] * N2 + q[2] * Q))
    A, B = tetra_terms(left), tetra_terms(right)
    for a, b in product(range(3), repeat=2):
        term = A[0][a] @ B[1][b] + B[0][a] @ A[1][b]
        H += 2 * q[3 + 3 * a + b] * (term + term.T)
    H *= 8
    if len(q) >= 28:
        for term_left, term_right, numerator in zip(
            vector_terms(left, right), vector_terms(right, left), q[12:28]
        ):
            coefficient = int(np.max(np.abs(term_left + term_right)))
            assert coefficient * abs(numerator) + int(np.max(np.abs(H))) < 2**58
            H += numerator * (term_left + term_right)
    assert np.array_equal(H, H.T)
    # Total spin raising operator. Together with symmetry/Hermiticity this verifies SU(2).
    raising = np.zeros_like(H)
    for i in range(128):
        for j in range(7):
            if i >> j & 1:
                raising[i ^ (1 << j), i] = 1
    assert int(np.max(np.abs(H))) < 2**44
    assert np.array_equal(H @ raising, raising @ H)
    assert int(np.max(np.abs(H))) < 2**44
    return H, 32768 * den


def pairs(triplet):
    if triplet:
        return np.array([[1, 0, 0], [0, 1, 0], [0, 1, 0], [0, 0, 1]], dtype=np.int64)
    return np.array([[0], [1], [-1], [0]], dtype=np.int64)


def compressed(H, x, y):
    U = np.kron(np.kron(np.eye(8, dtype=np.int64), pairs(x)), pairs(y))
    gram = (U * U).sum(axis=0)
    # A column has at most four signed entries; projection increases any
    # absolute entry at most sixteenfold. The bound also protects H@raising.
    assert int(np.max(np.abs(H))) < 2**44
    V = U.T @ H @ U
    assert np.array_equal(H @ U, U @ (V // gram[:, None]))
    # V/gram for target ket row, similarity transform below restores Hermiticity.
    assert not np.any(V % gram[:, None])
    return V // gram[:, None]


def symmetry(flag):
    modes = [flag[::-1], flag]
    return min(seq[k:] + seq[:k] for seq in modes for k in range(6))


def make_block(sector, reduced):
    dims = (2,) * 6 + tuple(2 * x + 1 for x in sector)
    strides = np.array([np.prod(dims[j + 1 :], dtype=int) for j in range(len(dims))])
    all_labels = np.arange(np.prod(dims), dtype=int)
    all_digits = np.array(np.unravel_index(all_labels, dims)).T
    active = np.flatnonzero(all_digits.sum(axis=1) == 3 + sum(sector))
    digits = all_digits[active]
    weights = 2 ** np.sum(digits[:, 6:] == 1, axis=1)
    inv = np.full(len(all_labels), -1, dtype=int)
    inv[active] = np.arange(len(active))
    H = csr_matrix((len(active), len(active)), dtype=np.int64)
    for c in range(6):
        prev = (c - 1) % 6
        following = (c + 1) % 6
        axes = [c, prev, following, prev + 6, c + 6]
        localdims = tuple(dims[j] for j in axes)
        where = np.ravel_multi_index(digits[:, axes].T, localdims)
        B = reduced[sector[prev], sector[c]]
        assert 6 * int(np.max(np.abs(B))) * int(np.max(weights)) < 2**57
        positions = (
            np.array(np.unravel_index(np.arange(len(B)), localdims)).T @ strides[axes]
        )
        rows = []
        cols = []
        vals = []
        for u in range(len(B)):
            cs = np.flatnonzero(where == u)
            for v in np.flatnonzero(B[:, u]):
                destination = inv[active[cs] + positions[v] - positions[u]]
                assert np.all(destination >= 0)
                rows.append(destination)
                cols.append(cs)
                vals.append(np.full(len(cs), B[v, u]))
        H += coo_matrix(
            (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
            shape=H.shape,
        ).tocsr()
    symmetric = H.multiply(weights[:, None]).tocsr()
    assert not (symmetric - symmetric.T).nnz
    return H, weights, symmetric


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("certificate", type=Path)
    ap.add_argument(
        "--operators",
        type=Path,
        help="Write sparse exact integer matrices for direct congruence checks",
    )
    args = ap.parse_args()
    d = json.loads(args.certificate.read_bytes())
    H, unit = local_hamiltonian(d["parameter_numerators"], d["parameter_denominator"])
    reduced = {(i, j): compressed(H, i, j) for i, j in product(range(2), repeat=2)}
    cases = Counter(symmetry(f) for f in product(range(2), repeat=6))
    levels = []
    total = 0
    for case, mult in sorted(cases.items()):
        V, w, K = make_block(case, reduced)
        sqrtw = np.sqrt(w)
        M = (
            V.astype(float)
            .multiply((sqrtw / unit)[:, None])
            .multiply(1 / sqrtw)
            .tocsr()
        )
        ev, evec = eigsh(
            M,
            which="SA",
            k=1,
            tol=3e-12,
            v0=np.random.default_rng(913).standard_normal(len(w)),
        )
        energy = float(ev[0])
        residual = float(np.linalg.norm(M @ evec[:, 0] - energy * evec[:, 0]))
        assert residual < 5e-9
        total += mult * len(w)
        if args.operators:
            args.operators.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(
                args.operators / ("".join(map(str, case)) + ".npz"),
                indptr=K.indptr,
                indices=K.indices,
                data=K.data,
                gram=w,
                den=unit,
            )
        levels.append(
            dict(
                sector="".join(map(str, case)),
                copies=mult,
                dimension=len(w),
                ritz=energy,
                residual=residual,
            )
        )
        print(levels[-1], flush=True)
    assert total == comb(18, 9) and sum(cases.values()) == 64 and len(cases) == 13
    out = dict(
        energy=min(c["ritz"] for c in levels),
        zero_magnetization_dimension=total,
        levels=levels,
    )
    (HERE / "spectra.json").write_text(json.dumps(out, indent=2) + "\n")
    print("minimum", out["energy"], "active dimension", total, flush=True)


if __name__ == "__main__":
    main()
