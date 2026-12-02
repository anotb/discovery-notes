"""Independently verify the seven-producible floor with full replica spin configurations."""

from fractions import Fraction
from pathlib import Path
from itertools import combinations
import argparse, json
import numpy as np
from scipy import sparse
from scipy.linalg import cholesky
from scipy.sparse.linalg import eigsh
from replicas import symmetric_kernel, shapes, graph_label

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

HERE = Path(__file__).resolve().parent
MUL32 = json.loads((HERE / "ring-coefficients.json").read_bytes())


def singlet():
    # Columns are tensor products of three noncrossing spin singlets. Their
    # span has the Catalan dimension 5 of spin zero among six spin-1/2 sites.
    pairings = [
        ((0, 1), (2, 3), (4, 5)),
        ((0, 1), (2, 5), (3, 4)),
        ((0, 3), (1, 2), (4, 5)),
        ((0, 5), (1, 2), (3, 4)),
        ((0, 5), (1, 4), (2, 3)),
    ]
    V = np.zeros((64, 5), dtype=np.int64)
    for j, links in enumerate(pairings):
        for s in range(64):
            if all(((s >> a) ^ (s >> b)) & 1 for a, b in links):
                V[s, j] = (-1) ** sum((s >> a) & 1 for a, b in links)
    gram = V.T @ V
    # Find and then verify the integer numerator of the orthogonal projector.
    D = 144
    U = np.rint(np.linalg.solve(gram, D * V.T)).astype(np.int64)
    assert np.array_equal(gram @ U, D * V.T)
    P = V @ U
    assert (
        np.array_equal(P @ P, D * P) and np.trace(P) == 5 * D and np.array_equal(P, P.T)
    )
    return sparse.csr_matrix(P), D


def ring_family():
    edges = [(i, (i + 1) % 6) for i in range(6)]
    B, g, den, X = symmetric_kernel(edges, 2, True)
    P, d = singlet()
    I = sparse.eye(64, format="csr", dtype=np.int64)
    G = sparse.diags(g, format="csr", dtype=np.int64)
    PP = X.T @ sparse.kron(P, P, format="csr") @ X
    one = X.T @ sparse.kron(I, P, format="csr") @ X
    two = X.T @ sparse.kron(P, I, format="csr") @ X
    assert not (one - two).nnz
    # Numerator of sym((P-i/n I) times (P-(i+1)/n I)).
    n = len(MUL32)
    assert n == 32 and all(type(c) is int and 0 <= c <= 1024 for c in MUL32)
    local_den = 32 * n**2 * d * d
    for i, c in enumerate(MUL32):
        Q = n**2 * PP - n * (2 * i + 1) * d * one + i * (i + 1) * d * d * G
        M = B * local_den + c * (den // 6) * Q
        assert not (M - M.T).nnz
        yield f"ring interval {i}/{n}", (M, g, den * local_den)


def prove(B, g, den, target):
    # Floor-round the exact symmetric candidate to a 2^-36 grid. The eigenvalue
    # cost of this entrywise step is at most n units by the row-sum bound.
    M = B.tocoo()
    M.sum_duplicates()
    assert M.has_canonical_format
    n = len(g)
    G = 2**36
    reserve = G // 2**17

    def convert(v):
        return int(v) * G // int(den)

    A = np.zeros((n, n), dtype=np.int64)
    A[M.row, M.col] = np.fromiter(
        map(convert, M.data), dtype=np.int64, count=len(M.data)
    )
    shift = np.array([(-target * int(w) * G).__floor__() for w in g], dtype=np.int64)
    A.flat[:: n + 1] += shift - reserve
    assert not np.any(A - A.T) and np.max(np.abs(A)) < 2**53
    F = np.rint(cholesky(A.astype(float) / G, lower=True) * 2**36).astype(np.int64)
    assert n * int(np.max(np.abs(F))) < 2**62 and int(np.max(np.abs(F))) < 2**53
    rmax = int(np.abs(F).sum(axis=1).max())
    cmax = int(np.abs(F).sum(axis=0).max())
    # Dot-product error under classical nearest-rounded binary64 accumulation.
    dot = Fraction(4 * n * rmax * cmax * G, 2**53 * 2**72)
    charge = -((-dot.numerator) // dot.denominator)
    L = F.astype(float) / (2**36)
    resid = 0
    for lo in range(0, n, 200):
        raw = np.ceil(
            G * np.abs(A[lo : lo + 200].astype(float) / G - L[lo : lo + 200] @ L.T)
        )
        assert int(np.max(raw)) * n < 2**62
        resid = max(resid, int(raw.astype(np.int64).sum(axis=1).max()))
    # At most n units for matrix quantization, 1 extra for diagonal quantization.
    error = 2 * resid + charge + n + 1
    assert error < reserve, (n, error, reserve)
    ig = 1 / np.sqrt(g)
    h = B.astype(float).multiply((ig / den)[:, None]).multiply(ig).tocsr()
    val = (
        float(
            eigsh(
                h,
                k=1,
                which="SA",
                tol=2e-10,
                return_eigenvectors=False,
                v0=np.random.default_rng(318).normal(size=n),
            )[0]
        )
        if n > 3
        else float(np.linalg.eigvalsh(h.toarray())[0])
    )
    return dict(dimension=n, ritz=val, reserve_units=reserve, error_units=error, grid=G)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    target = Fraction(-47, 100)
    shallow = Fraction(-17, 40)
    rows = []
    for k in range(1, 8):
        for s in shapes(k):
            name = graph_label(s)
            if name == "cycle6":
                continue
            m = 4 if k == 4 else 3 if k == 5 else 2
            row = prove(*symmetric_kernel(s, m), shallow if k <= 5 else target)
            rows.append(dict(name=name, k=k, **row))
    for name, S in ring_family():
        rows.append(dict(name=name, k=6, **prove(*S, target)))
    assert len(rows) == 72
    for r in rows:
        print(r["name"], r["dimension"], r["ritz"], r["error_units"])
    print("Lower floor:", target, "of", len(rows), "positivity checks")
    if args.output:
        args.output.write_text(
            json.dumps(
                dict(target=str(target), five_producible=str(shallow), checks=rows),
                indent=2,
            )
            + "\n"
        )


if __name__ == "__main__":
    main()
