"""Integer certification for tetrahedral population bounds, using an exact variational trial state."""

import os, sys, json, math, runpy
from fractions import Fraction as F
from pathlib import Path
from itertools import product, combinations

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from scipy import sparse, linalg

D = Path(__file__).resolve().parent
S = D.parent
sys.path.insert(0, str(S))
from crown_matrix import (
    Block,
    canonical,
    scaled_matrix,
    DEN,
    certify,
    row_norm_max,
    swap,
)
from vector_terms import VECTOR_DEN, vector_gram


def local12(k):
    ident = np.eye(16, dtype="int64")
    w = np.array([int(j).bit_count() for j in range(16)])
    # Twice as many bits in the denominator would be unnecessary; 12 is
    # a common multiple of C(4,m) for m=0,1,2,3,4.
    p = np.where(
        w[:, None] == w[None, :],
        (12 // np.array([math.comb(4, int(v)) for v in w]))[:, None],
        0,
    )
    if k == 1:
        p = (
            18 * ident
            + 3 * sum(2 * swap(i, j) - ident for i, j in combinations(range(4), 2))
            - 3 * p
        )
    assert (
        np.array_equal(p @ p, 12 * p) and int(np.trace(p)) == (5 if k == 2 else 9) * 12
    )
    return p


def project_gram(mask, k):
    b = Block(mask)
    q = local12(k)
    terms = sparse.csr_matrix((b.size, b.size), dtype="int64")
    for i in range(6):
        t = mask[i]
        out = np.array(
            [[1, 0, 0], [0, 1, 0], [0, 1, 0], [0, 0, 1]]
            if t
            else [[0], [1], [-1], [0]],
            dtype="int64",
        )
        U = np.kron(np.eye(4, dtype="int64"), out)
        norms = np.diag(U.T @ U)[:, None]
        num = 2 * U.T @ q @ U
        assert not np.any(num % norms)
        op = num // norms
        assert np.array_equal(U @ op, 2 * q @ U)
        terms += b.embed(op, [i, (i + 1) % 6, 6 + i])
    Q = terms.multiply(b.norm[:, None]).tocsr()
    assert (Q - Q.T).nnz == 0
    return Q  # sum P/12 with overall denominator 288


def verify_tilt(path):
    cert = json.loads(path.read_bytes())
    spin, sign, scale, snum, w = (
        cert["spin"],
        cert["sign"],
        cert["scale"],
        cert["snum"],
        cert["wnum"],
    )
    u = F(*cert["energy_upper"])
    target = sign * F(*cert["population_bound"]) / 2
    assert spin in [1, 2] and sign in [-1, 1] and len(w) == 28 and scale == 1 << 20
    assert F(13) > (-12 * u - 2) ** 2 and -12 * u - 2 > 0
    bounds = []
    common = VECTOR_DEN * scale
    adjustment = 9 * common * (F(snum, scale) * u + target)
    assert adjustment.denominator == 1 and snum > 0
    masks = sorted({canonical(m) for m in product([0, 1], repeat=6)})
    dimensions = {}
    for mask in masks:
        base, nrm = scaled_matrix(mask, [0] * 12, 1, 0)
        mixed, _ = vector_gram(mask, w, scale, 0)
        proj = project_gram(mask, spin)
        # 9*common times weighted shifted Gram matrix. Divide by an extra eight
        # when proving positivity to keep the floating limb norm modest.
        assert 9 * common % 288 == 0
        assembled_norm = (
            9 * row_norm_max(mixed)
            + abs((snum - scale) * 9 * (VECTOR_DEN // DEN)) * row_norm_max(base)
            + 9 * common // 288 * row_norm_max(proj)
            + abs(int(adjustment)) * int(max(nrm))
        )
        assert assembled_norm < 2**60
        B = (
            9 * mixed
            + base * ((snum - scale) * 9 * (VECTOR_DEN // DEN))
            + proj * (sign * (9 * common // 288))
            - sparse.diags(nrm, format="csr", dtype="int64") * int(adjustment)
        )
        assert (B - B.T).nnz == 0 and row_norm_max(B) < 2**60
        dimensions[mask] = len(nrm)
        rec = certify(B, 8 * common)
        rec["mask"] = "".join(map(str, mask))
        bounds.append(rec)
    assert len(masks) == 13
    assert sum(
        dimensions[canonical(m)] for m in product((0, 1), repeat=6)
    ) == math.comb(18, 9)
    slope = F(snum, scale)
    intercept = target + slope * u
    print(
        f"spin {spin}: all sectors passed; largest row error {max(r['gram_absolute_rowsum_grid'] for r in bounds)}/{1 << 40}.",
        flush=True,
    )
    return sign, slope, intercept


def main():
    upper = runpy.run_path(str(S / "entanglement-depth" / "upper" / "verify.py"))
    trial = sum(upper["trial_energy"](edges, 64) for edges in upper["build"]()) / 48
    U = F("-0.47121610")
    assert trial < U
    for name, previously_verified in [
        ("triplet_lower", F(145306231952543, 536870912000000)),
        ("quintet_upper", F(64244921527141, 671088640000000)),
    ]:
        sign, s, b = verify_tilt(D / (name + ".json"))
        population = 2 * sign * (b - s * U)
        assert population == previously_verified
        print(name, population, f"{100 * float(population):.12f}%", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without Python -O.")
    main()
