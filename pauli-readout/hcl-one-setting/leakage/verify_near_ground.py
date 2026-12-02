"""Exact energies for two indistinguishable 15-degree readout preparations."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys

from flint import fmpz_mat


def verify(auditor, source, data):
    sys.path.insert(0, str(auditor))
    from verify_four import restrict

    H, scale = restrict(source)
    n = len(H)
    energy_floor = Fraction(-464017, 1000)
    # det(xI+(H-floor I)) has only negative real roots if its coefficients
    # are strictly positive: the matrix is symmetric and it has no root x>=0.
    negative = [[-energy_floor.denominator * v for v in row] for row in H]
    for j in range(n):
        negative[j][j] += energy_floor.numerator * scale
    assert all(int(v) > 0 for v in fmpz_mat(negative).charpoly().coeffs())
    witness = json.loads(data.read_text(encoding="utf-8"))
    a, b = witness["real"], witness["imag"]
    d = witness["phase_denominator"]
    site = witness["orbital"]
    assert len(a) == len(b) == 100 and site == 9 and d == 85
    energies = []
    for sign in (-1, 1):
        z = [sign * (1 if i // 10 == site else -1) for i in range(n)]
        x = [d * v - zz * w for v, w, zz in zip(a, b, z)]
        y = [d * w + zz * v for v, w, zz in zip(a, b, z)]
        numerator = sum(
            (x[i] * x[j] + y[i] * y[j]) * H[i][j] for i in range(n) for j in range(n)
        )
        energies.append(
            Fraction(numerator, scale * sum(v * v + w * w for v, w in zip(x, y)))
        )
    # tan(15 degrees)^2 = 7-4 sqrt(3) < 9/125. For tan(phi)=1/d,
    # ell/(1-ell)=tan(15 degrees)^2/(d²+1).
    assert Fraction(433, 250) ** 2 < 3 and 7 - 4 * Fraction(433, 250) == Fraction(
        9, 125
    )
    assert Fraction(9, 125 * (d * d + 1)) < Fraction(1, 100000)
    assert max(energies) - energy_floor < Fraction(7, 1000)
    assert abs(energies[0] - energies[1]) / 2 > Fraction(17, 10000)
    print("Sector energy floor:", float(energy_floor))
    print("Conditional energies:", *[float(v) for v in energies])
    print("Half-gap in millihartree:", float(500 * abs(energies[0] - energies[1])))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--auditor", type=Path, default=here.parent / "independent")
    parser.add_argument(
        "--source", type=Path, default=here.parents[1] / "larger/inputs/HClJW.txt"
    )
    args = parser.parse_args()
    verify(args.auditor, args.source, here / "two-states.json")
