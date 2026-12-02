"""A second positivity proof using a direct seven-spin assembly and a residual enclosure."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["OMP_NUM_THREADS"] = "4"
import argparse
from fractions import Fraction
from pathlib import Path
import json

import numpy as np
from scipy.linalg import cholesky
from itertools import product
from collections import Counter
from math import comb
from spectrum import local_hamiltonian, compressed, symmetry, make_block

if not __debug__:
    raise RuntimeError("Enable Python assertion checks for this verifier.")


def upward(a, b):
    return (a + b - 1) // b


def prove(K, weights, den, target):
    # K/den is the symmetric Gram form of H in the unnormalized pair basis.
    n = K.shape[0]
    grid = 2**40
    scale = 2**38
    safety = 2**-19
    assert (den * target).denominator == 1
    M = K.toarray()
    M.flat[:: n + 1] -= weights * int(den * target)
    assert den % 2**19 == 0
    M.flat[:: n + 1] -= den // (2**19)
    assert int(np.abs(M).max()) < 2**53 and den.bit_count() == 1
    proposal = cholesky(M.astype(float) / den, lower=True, check_finite=True)
    F = np.rint(proposal * scale).astype(np.int64)
    del proposal
    assert int(np.abs(F).max()) < 2**53 and n * int(np.abs(F).max()) < 2**62
    row = int(np.abs(F).sum(axis=1).max())
    col = int(np.abs(F).sum(axis=0).max())
    # Under classical binary64 arithmetic the entrywise product-error matrix
    # is bounded by gamma_(2n) |L| |L'|. The maximum absolute row sum of the
    # latter product is at most norm_inf(L) * norm_1(L), bounded exactly here.
    # For the present n, gamma_(2n) < 4 n 2^-53.
    assert 2 * n < 2**52 and np.finfo("float64").nmant == 52
    product_charge = upward(4 * n * row * col * grid, 2**53 * scale**2)
    L = F.astype(float) / scale
    del F
    observed = 0
    for i in range(0, n, 192):
        S = M[i : i + 192].astype(float) / den
        P = L[i : i + 192] @ L.T
        E = np.abs(S - P)
        # All exact dot-product contributions lie on a 2^-76 grid, and all
        # operands and intermediates are finite and far above subnormal range.
        # Doubling a nearest-rounded absolute difference bounds the exact one.
        C = np.ceil(E * grid)
        assert np.isfinite(C).all() and int(C.max()) * n < 2**62
        observed = max(observed, int(C.astype(np.int64).sum(axis=1).max()))
    error = 2 * observed + product_charge
    assert error < grid // 2**19
    return dict(
        size=n,
        error_units=error,
        product_units=product_charge,
        subtraction_units=2 * observed,
        grid=grid,
        margin_units=grid // 2**19 - error,
    )


def main():
    p = argparse.ArgumentParser()
    p.add_argument("candidate", type=Path)
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    c = json.loads(args.candidate.read_bytes())
    w = c["parameter_numerators"]
    d = c["parameter_denominator"]
    assert len(w) in (12, 28) and max(abs(v) for v in w) < d <= 2**22
    t = Fraction(c["target_numerator"], d)
    H, den = local_hamiltonian(w, d)
    S = {(i, j): compressed(H, i, j) for i, j in product(range(2), repeat=2)}
    cases = Counter(symmetry(x) for x in product(range(2), repeat=6))
    log = []
    count = 0
    for mask, copies in sorted(cases.items()):
        _, g, K = make_block(mask, S)
        r = prove(K, g, den, t)
        count += len(g) * copies
        r["sector"] = "".join(map(str, mask))
        log.append(r)
        print(r, flush=True)
    assert count == comb(18, 9) == 48620
    if args.output:
        args.output.write_text(
            json.dumps({"target": str(t), "sectors": log}, indent=2) + "\n"
        )


if __name__ == "__main__":
    main()
