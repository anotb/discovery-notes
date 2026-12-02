"""This 16-state identity excludes the exceptional zero-quintet energy."""

from itertools import combinations, product
from math import comb
import numpy as np
from zero_weight import inertia


def symmetric(mask, scale):
    result = np.zeros((16, 16), dtype=np.int64)
    for u in range(16):
        for v in range(16):
            n = (u & mask).bit_count()
            if (u & ~mask) == (v & ~mask) and n == (v & mask).bit_count():
                denominator = comb(mask.bit_count(), n)
                assert scale % denominator == 0
                result[u, v] = scale // denominator
    assert np.array_equal(result @ result, scale * result)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    q = symmetric(15, 12)  # 12 P2
    faces = [symmetric(15 ^ (1 << i), 3) for i in range(4)]  # 3 R_i
    # A spin-two tetra has all four faces symmetric, a triplet has total
    # face weight 4/3, and a singlet has all face weights zero.
    p1 = 3 * sum(faces) - 3 * q  # 12 P1
    assert np.trace(p1) == 108 and np.array_equal(p1 @ p1, 12 * p1)
    assert not (q @ p1).any()
    L = np.zeros_like(q)
    for a, b in combinations(faces, 2):
        d = a @ b - b @ a
        L += d.T @ d
    assert np.array_equal(12 * L, 32 * p1)
    print("Sum of the six face-commutator squares = (32/81) P1.")
    # A fixed assignment of the three other face-projector counts entering
    # each neighboring star gives four shifts k_i=0..3. For k>=1,
    # (R+k-1)^2 >= R^2, so the endpoint checks k in {0,1} suffice.
    eye = np.eye(16, dtype=np.int64)
    for counts in product(range(2), repeat=4):
        square_sum = np.zeros_like(eye)
        for R, k in zip(faces, counts):
            M = R + 3 * (k - 1) * eye
            square_sum += M @ M
        triple_bound = 4 * square_sum - p1
        pos, zero = inertia(triple_bound.astype(object))
        assert pos + zero == 16
    print("All 16 assignments give sum_i (R_i + k_i - 1)^2 >= P1/3.")
