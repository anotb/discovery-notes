"""Closed-form trapezoidal-base energy and exact checks on the residual bracket."""

from fractions import Fraction as Q
from itertools import product
from flint import arb, ctx

from bracket import CORNERS, bracket, chebyshev_error, dot, fq


def energy(result, label, nodal):
    return (
        sum(
            nodal[i] * nodal[j] * result["consistent"][i][j]
            for i, j in product(range(5), repeat=2)
        )
        + result[label] * dot(nodal, result["direction"]) ** 2
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    ctx.prec = 128
    nodal = [u * v for u, v in CORNERS] + [0]
    for gamma in map(Q, ["0", "0.5", "0.8", "0.9", "0.99"]):
        vertices = [[u * (1 - gamma * v), v, 1] for u, v in CORNERS] + [[0, 0, 0]]
        z = arb(fq(gamma))
        i0 = ((1 + z) / (1 - z)).log() / z if gamma else arb(2)
        exact = 2 * (i0 + 4 * (i0 - 2) / z**2) / 9 if gamma else arb(fq(Q(28, 27)))
        prior = Q(0)
        for n in (1, 2, 3, 4):
            r = bracket(vertices, n)
            g, lo, hi = (energy(r, t, nodal) for t in ("gauss", "lower", "upper"))
            assert g >= prior and g <= lo <= hi
            assert not (arb(fq(lo)) > exact or arb(fq(hi)) < exact)
            tol = chebyshev_error(*r["det_range"], n)
            assert not ((1 - arb(fq(tol))) * exact > arb(fq(g)))
            if n == 2:
                assert g == Q(28, 27) / (1 - gamma**2 / 3)
                print(
                    "taper",
                    float(gamma),
                    "exact energy",
                    exact.str(11),
                    "Gauss error percent",
                    (100 * (1 - arb(fq(g)) / exact)).str(8),
                )
            prior = g
