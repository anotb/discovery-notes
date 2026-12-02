"""Replay the ten-state primal obstruction. Only exact integer/Fraction arithmetic enters the assertions."""

import json, sys
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import numpy as np
from verify_populations import project_gram
from crown_matrix import scaled_matrix, DEN
from crown_matrix import Block
from vector_terms import VECTOR_DEN, vec_ops


def raw_mats(m):
    H, D = scaled_matrix(m, [0] * 12, 1, 0)
    out = [H * int(VECTOR_DEN // DEN)]
    for j in range(12):
        w = [0] * 12
        w[j] = 1
        A, _ = scaled_matrix(m, w, 2, 0)
        out.append((A - 2 * H) * int(VECTOR_DEN // DEN))
    out += [h.multiply(D[:, None]).tocsr() for h in vec_ops(m)]
    return out


def numerator(y, A):
    # The inner sparse multiplication fits in int64; the final sum uses Python integers.
    nmax = int(abs(A).sum(axis=1).max()) * int(max(abs(y), default=0))
    assert nmax < 2**62
    return sum(int(a) * int(b) for a, b in zip(y, A @ y) if a and b)


def main():
    here = Path(__file__).resolve().parent
    data = json.loads((here / "zero_quintet_mixture.json").read_bytes())
    mean = [F(0)] * 29
    mass = F(0)
    cache = {}
    for state in data["states"]:
        mask = tuple(state["mask"])
        assert len(mask) == 6 and all(v in (0, 1) for v in mask)
        block = Block(mask)
        y = np.zeros(block.size, dtype=np.int64)
        pos = state["positions"]
        assert len(pos) == len(set(pos)) == len(state["coefficients"]) and all(
            0 <= j < block.size for j in pos
        )
        y[pos] = state["coefficients"]
        w = F(*map(int, state["weight"]))
        assert w > 0
        N = sum(int(a) ** 2 * int(d) for a, d in zip(y, block.norm))
        assert N > 0
        if mask not in cache:
            cache[mask] = raw_mats(mask), project_gram(mask, 2)
        H, P = cache[mask]
        assert int(abs(P).sum(axis=1).max()) * int(max(abs(y))) < 2**62
        assert not (P @ y).any()
        mass += w
        for j, M in enumerate(H):
            mean[j] += w * F(numerator(y, M), N * VECTOR_DEN)
    assert mass == 1 and all(v == 0 for v in mean[1:])
    assert mean[0] == F(*map(int, data["energy_upper_rational"])) < F("-0.489472")
    print(
        f"Ten-state mixture: quintet weight exactly zero, all 28 counterterm means exactly zero, energy {float(mean[0]):.12f} J/spin."
    )


if __name__ == "__main__":
    main()
