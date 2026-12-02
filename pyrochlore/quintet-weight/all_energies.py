"""Uniform lower bound on mean quintet probability in any stationary state."""

from fractions import Fraction as F
from math import prod
from verify import star, certificate
from zero_weight import inertia


def form(r):
    _, norms, W, L, outer, I = star(r)
    scale = 73728
    offset = 3 - F(3 * r, 2) - (r - 1) ** 2 + F(1, 8192)
    assert (scale * offset).denominator == 1
    comm = W @ L - L @ W  # 48 times [V,P]
    B = (scale // 4) * W + int(scale * offset) * I
    B += 4096 * ((scale // 12) * L + (scale // 8) * outer)
    B -= 64 * (scale // 2304) * (comm @ comm)
    B = B.multiply(norms[:, None]).tocsr()
    assert (B - B.T).nnz == 0
    return B


if __name__ == "__main__":
    for r, shift in enumerate([8192, 4, 8192, 65536, 65536]):
        B = form(r)
        if r == 1:
            # Exact fraction-free elimination resolves the five small eigenvalues.
            signature = inertia(B.toarray().astype(object))
            assert signature == (112, 0)
            print(r, "exact positive pivots", signature[0], flush=True)
        else:
            print(r, certificate(B, shift), flush=True)
    C = 6 * prod(18 + 5 * j for j in range(1, 9))
    q = F(1, 10**7)
    d = F(1, 22)
    budget = d - F(1, 8192) - 20480 * q
    assert budget > 0 and budget**9 > 64**9 * C**2 * q**8
    # sqrt(d)<2/9. Tetrahedron consistency gives p1 <= 12 d.
    assert d < F(2, 9) ** 2
    assert 12 * d < F(3, 4) * (1 - F(2, 9) - 4 * q)
    print("Every stationary state has q > 1 in 10,000,000, uniformly in energy.")
    # At an instant of exactly zero quintet weight, stationarity and the spectral
    # moment are unnecessary. The two local forms directly bound the curvature.
    assert F(1, 21) < F(2, 9) ** 2
    assert F(12, 21) < F(3, 4) * (1 - F(2, 9))
    assert (F(1, 21) - F(1, 8192)) / 64 > F(1, 1400)
    print("For q(0)=0, half the initial curvature in units (J/hbar)^2 exceeds 1/1400.")
    # The norm remainder in the evolved local projector is at most
    # (6 * 23 / 2) * tau**2. For these times it costs less than half the slope.
    assert 4 * 1400 * F(69, 6000) ** 2 < 1
    print("For 0 < |Jt/hbar| <= 1/6000 and q(0)=0, q(t) > (Jt/hbar)^2/5600.")
