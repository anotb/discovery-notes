"""Exact site-product tomography on one-hole registers. Uses only the Python standard library."""

import argparse
from fractions import Fraction as F
from itertools import combinations, product
from math import prod

C, S = F(3, 5), F(4, 5)


def azimuth(n, setting, i):
    if setting == 0:
        return F(1), F(0)
    t = F(i, n)
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


def axis(n, setting, i):
    """Measurement axis (X,Y,Z components) for site i in register setting 0 or 1."""
    x, y = azimuth(n, setting, i)
    return S * x, S * y, C


def difference(n, i, j):
    x, y = azimuth(n, 1, i)
    u, v = azimuth(n, 1, j)
    return x * u + y * v, x * v - y * u


def single_shot(outcomes, setting):
    """Return the contributions to all local Hermitian basis coordinates from this shot.

    Sum the two setting-specific means. For multiple registers multiply the
    corresponding local scores on the same shot, then sum the joint-setting means.
    D_i=|i><i|, R_ij=|i><j|+|j><i|, V_ij=i(|i><j|-|j><i|).
    """
    assert setting in (0, 1) and all(y in (-1, 1) for y in outcomes)
    n = len(outcomes)
    scores = {("D", i): (1 + y / C) / 2 if setting == 0 else F(0)
              for i, y in enumerate(outcomes)}
    for i, j in combinations(range(n), 2):
        rotated = (outcomes[i] + C) * (outcomes[j] + C) / (S * S)
        cosine, sine = difference(n, i, j)
        scores["R", i, j] = rotated if setting == 0 else F(0)
        scores["V", i, j] = rotated * (-cosine if setting == 0 else 1) / sine
    return scores


def physical_effect(n, setting, ys, row, col):
    """One entry of the compressed physical product of (I + outcome * A)/2."""
    re, im = F(1), F(0)
    for i, outcome in enumerate(ys):
        x, y, z = axis(n, setting, i)
        r, c = int(i != row), int(i != col)  # The indicated hole is bit zero.
        if r == c:
            a, b = (1 + outcome * z * (-1) ** r) / 2, F(0)
        else:
            a, b = outcome * x / 2, (-1 if r == 0 else 1) * outcome * y / 2
        re, im = re * a - im * b, re * b + im * a
    return re, im


def exhaustive_check(n):
    # Directly sum every physical product-projector outcome, without the moment formula.
    for r, c in product(range(n), repeat=2):
        recovered = {}
        for b in (0, 1):
            for ys in product((-1, 1), repeat=n):
                re, im = physical_effect(n, b, ys, r, c)
                for label, weight in single_shot(ys, b).items():
                    a, d = recovered.get(label, (0, 0))
                    recovered[label] = a + weight * re, d + weight * im
        assert len(recovered) == n * n
        for label, actual in recovered.items():
            if label[0] == "D":
                expected = (int(r == c == label[1]), 0)
            else:
                _, i, j = label
                forward, reverse = (r, c) == (i, j), (r, c) == (j, i)
                expected = (int(forward or reverse), 0) if label[0] == "R" else (0, int(forward) - int(reverse))
            assert actual == expected, (n, r, c, label, actual)


def check_register(n):
    assert n >= 2
    for b, i in product((0, 1), range(n)):
        x, y, z = axis(n, b, i)
        assert x * x + y * y + z * z == 1
    for i, j in combinations(range(n), 2):
        cosine, sine = difference(n, i, j)
        assert cosine * cosine + sine * sine == 1 and sine > 0
        assert any(((i >> bit) & 1) != ((j >> bit) & 1)
                   for bit in range((n - 1).bit_length()))
        # The physical product contributes <0|A_i|1><1|A_j|0> in row i, column j.
        components = []
        for b in (0, 1):
            xi, yi, zi = axis(n, b, i)
            xj, yj, zj = axis(n, b, j)
            components.append(((xi*xj + yi*yj)/(S*S), (xi*yj - yi*xj)/(S*S)))
            # Verify the whole diagonal after the singleton corrections in the score.
            for r in range(n):
                di = zi * (1 if r == i else -1)
                dj = zj * (1 if r == j else -1)
                assert di*dj + C*di + C*dj + C*C == 0
        assert components[0] == (1, 0)
        recovered_v = tuple((q - cosine*p)/sine for p, q in zip(*components))
        assert recovered_v == (0, 1)
    return n * n


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sizes", type=int, nargs="*", default=[10, 10])
    args = parser.parse_args()
    for n in (2, 3, 4):
        exhaustive_check(n)
    dimensions = [check_register(n) for n in args.sizes]
    print("All physical product outcomes replayed for two, three and four modes.")
    print(f"{2**len(dimensions)} settings span {prod(dimensions)} Hermitian coordinates on {args.sizes}.")
