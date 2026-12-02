"""Prove the energy witnesses using integer two-copy or higher-copy cluster matrices."""

from pathlib import Path
from itertools import combinations, combinations_with_replacement
from math import gcd, lcm
import json, sys, argparse
import numpy as np
from scipy import sparse
from clusters import shapes, system

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from crown_matrix import certify

if not __debug__:
    raise RuntimeError("Run Python without -O.")


def integer_projector():
    # On six spins, 2*S_tot² = 9 I + sum_{i<j} 4 S_i.S_j.
    I = np.eye(64, dtype=np.int64)
    T = 9 * I
    for i, j in combinations(range(6), 2):
        for word in range(64):
            flip = ((word >> i) ^ (word >> j)) & 1
            T[word, word] += 1 - 2 * flip
            if flip:
                T[word, word ^ (1 << i) ^ (1 << j)] += 2
    den = 4 * 12 * 24
    P = (4 * I - T) @ (12 * I - T) @ (24 * I - T)
    assert np.array_equal(P @ P, den * P) and np.trace(P) == 5 * den
    common = gcd(int(np.gcd.reduce(P.ravel())), den)
    return sparse.csr_matrix(P // common), den // common


def ring_witness():
    P, den = integer_projector()
    occ = [
        (a, b)
        for a, b in combinations_with_replacement(range(64), 2)
        if a.bit_count() + b.bit_count() == 6
    ]
    rows = []
    cols = []
    for j, (a, b) in enumerate(occ):
        for x, y in set(((a, b), (b, a))):
            rows.append(64 * x + y)
            cols.append(j)
    X = sparse.csr_matrix(
        (np.ones(len(rows), dtype=np.int64), (rows, cols)), shape=(4096, len(occ))
    )
    I = sparse.eye(64, dtype=np.int64, format="csr")
    Q2 = X.T @ sparse.kron(P, P, format="csr") @ X
    Q1 = X.T @ sparse.kron(P, I, format="csr") @ X
    assert (Q1 - X.T @ sparse.kron(I, P, format="csr") @ X).nnz == 0
    return den, Q1, Q2


def verify_integer(B):
    assert (B - B.T).nnz == 0
    # Dividing by any positive number preserves the inertia. Choose a dyadic
    # normalization so the Gram proposal has order-one to order-ten entries.
    n = 1 << max(0, int(abs(B).max()).bit_length() - 4)
    return certify(B, n)


def prove(out):
    receipt = []
    assert [len(list(shapes(k))) for k in range(1, 8)] == [1, 1, 2, 3, 5, 10, 19]
    for k in range(1, 8):
        for ix, edges in enumerate(shapes(k)):
            # The 5-producible witness uses extra copies on only the 4- and 5-site cases.
            m = 4 if k == 4 else 3 if k == 5 else 2
            B, g, den = system(edges, m)
            G = sparse.diags(g, dtype=np.int64, format="csr")
            if k <= 5:
                # -17/40 per site.
                scale = lcm(den, 40)
                N = (scale // den) * B + (17 * k * (scale // 40)) * G
                rec = verify_integer(N)
                receipt.append(dict(k=k, shape=ix, copies=m, bin=None, **rec))
                continue
            if not (
                k == 6
                and all(sum(v in e for e in edges) == 2 for v in set.union(*edges))
            ):
                scale = lcm(den, 100)
                N = (scale // den) * B + (47 * k * (scale // 100)) * G
                rec = verify_integer(N)
                receipt.append(dict(k=k, shape=ix, copies=m, bin=None, **rec))
                continue
            pd, Q1, Q2 = ring_witness()
            bins = 32
            params = json.loads((HERE / "ring-coefficients.json").read_text())
            assert len(params) == bins and all(
                type(t) == int and 0 <= t <= 1000 for t in params
            )
            termden = 32 * bins**2 * pd**2
            scale = lcm(den, 100, termden)
            for i, lam32 in enumerate(params):
                # A product's singlet probability in [i/32,(i+1)/32] makes
                # the added form nonpositive. X.T(... )X uses unnormalized orbit sums.
                C = (
                    bins**2 * Q2
                    - bins * (2 * i + 1) * pd * Q1
                    + i * (i + 1) * pd**2 * G
                )
                N = (
                    (scale // den) * B
                    + 47 * k * (scale // 100) * G
                    + lam32 * (scale // termden) * C
                )
                rec = verify_integer(N)
                receipt.append(dict(k=k, shape=ix, copies=m, bin=i, **rec))
        print(
            "verified",
            k,
            "sites;",
            len(receipt),
            "positive matrix checks so far",
            flush=True,
        )
    assert len(receipt) == 72
    if out:
        out.write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path)
    prove(ap.parse_args().output)
