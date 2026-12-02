"""Physical bit-basis proof for the six commutators of spin-3/2 face projectors."""

from itertools import combinations, permutations, product

import numpy as np


def check():
    eye = np.eye(16, dtype=np.int64)

    def permute(sites, targets):
        M = np.zeros((16, 16), dtype=np.int64)
        for bits in range(16):
            x = bits
            for i, j in zip(sites, targets):
                if ((bits >> i) ^ (bits >> j)) & 1:
                    x ^= 1 << j
            M[x, bits] += 1
        return M

    # 6 R_i = sum of the six spin permutations on the face opposite site i.
    R = []
    for i in range(4):
        face = [j for j in range(4) if j != i]
        r = sum((permute(face, p) for p in permutations(face)), np.zeros_like(eye))
        assert np.array_equal(r @ r, 6 * r)
        R.append(r)
    # For four halves S^2 is the sum of the six spin swaps.
    M = sum(
        (permute((i, j), (j, i)) for i, j in combinations(range(4), 2)),
        np.zeros_like(eye),
    )
    P8 = M @ (6 * eye - M)
    assert np.array_equal(P8 @ P8, 8 * P8) and np.trace(P8) == 72
    C = np.zeros_like(eye)
    for a, b in combinations(R, 2):
        comm = a @ b - b @ a
        C += comm.T @ comm
    assert np.array_equal(C, 64 * P8)
    # 64/6^4 * 8 = 32/81.
    print(
        "sum_{i<j} [R_i,R_j]^dag [R_i,R_j] = (32/81) P1 exactly on all 16 basis vectors."
    )
    # k_i in {0,1,2,3}, all k_i>=2 are worse than k_i=1 since R_i is a projector.
    for k in product((0, 1), repeat=4):
        terms = [rr + 6 * (ki - 1) * eye for rr, ki in zip(R, k)]
        # 72 [sum (R_i+k_i-1)^2-P1/3].
        m = (2 * sum((t @ t for t in terms), np.zeros_like(eye)) - 3 * P8).astype(
            object
        )
        assert np.array_equal(m, m.T)
        # All coefficients of det(xI+m) are nonnegative iff a real symmetric
        # m has no negative eigenvalue. Compute them by Newton identities.
        unit = eye.astype(object)
        mat = unit
        for j in range(1, 17):
            v = m @ mat
            tr = int(np.trace(v))
            assert tr % j == 0 and tr >= 0
            mat = (tr // j) * unit - v
    print("All 16 commuting outer-count patterns give sum (R_i+k_i-1)^2 >= P1/3.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check()
