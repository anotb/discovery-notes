"""Closed-form controls for the fused crown representation and its absolute normalization."""

from itertools import product
import numpy as np
from scipy import sparse
from crown_matrix import DEN, canonical, scaled_matrix


def main():
    scale = 1 << 22
    masks = sorted({canonical(m) for m in product([0, 1], repeat=6)})
    # alpha=1/2 makes six isolated outer dimers of strength 1/2.
    # Each singlet has energy -3/8 and each triplet +1/8.
    for mask in masks:
        coeff = [scale // 2] + [0] * 11
        expected = (2 * sum(mask) - 9) * scale // 4
        B, _ = scaled_matrix(mask, coeff, scale, expected)
        assert B.nnz == 0 or (B.data == 0).all()
    # All parameters zero leaves the ordinary six-site Heisenberg ring at J=1/2.
    B, norm = scaled_matrix((0,) * 6, [0] * 12, scale, 0)
    assert np.all(norm == 1)
    h = B.toarray() / (DEN * scale)
    eg = float(np.linalg.eigvalsh(h)[0])
    exact = -0.5 - np.sqrt(13) / 4
    assert abs(eg - exact) < 1e-12
    print(
        f"All 13 dimer checks are exact. The six-spin ring gives {eg:.12f}; analytic value {exact:.12f}."
    )


if __name__ == "__main__":
    main()
