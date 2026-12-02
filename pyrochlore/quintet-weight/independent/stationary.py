"""Independent absolute lower bound at every stationary energy density."""

from fractions import Fraction as F
from math import prod

from verify import blocks, coercive, positive
from faces import check as verify_face_compatibility


def main():
    alpha, beta = 4096, 78
    mu, eps = F(7, 4), F(1, 256)
    for r, shift in enumerate((64, 6, 128, 4096, 8192)):
        eye, gram, W, central, outer = blocks(r)
        constant = 3 - F(3, 2) * r - mu * (r - 1) ** 2 + eps
        matrix = coercive(eye, gram, W, central, outer, alpha, beta, 4 * constant)
        # Changing the integer scale tunes the precision on this near-zero block.
        scale = 16 if r == 1 else 1
        receipt = positive(scale * matrix, scale * shift)
        print("positive stationary constraint", r, receipt["dimension"])
    verify_face_compatibility()
    order = 9
    C = 6 * prod(18 + 5 * j for j in range(1, order))
    q = F(1, 6_000_000)
    d = F(1, 21)
    # The local inequality and stationarity imply mean(r-1)^2 < d if the
    # average quintet weight is <= q. Every comparison here is rational.
    gap = mu * d - eps - 5 * alpha * q
    assert gap > 0 and gap**order > beta**order * q ** (order - 1) * C**2
    # The tetrahedral constraint gives p1 <= 12d, while
    # p1 >= (3/4)(1-sqrt(d))-3q follows from the mean of r.
    upper_sqrt = F(7, 32)
    assert upper_sqrt**2 > d and F(3, 4) * (1 - upper_sqrt) - 3 * q > 12 * d
    print("All stationary states have spatial quintet weight >", q)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    main()
