"""Check the rounded Cartesian nodes with exact rational arithmetic. Standard library only."""

import csv
import random
from fractions import Fraction
from itertools import product
from math import factorial
from pathlib import Path


def moment(a, b, c):
    if a % 2 or b % 2:
        return Fraction(0)
    return Fraction(
        4 * factorial(a + b + 2) * factorial(c),
        (a + 1) * (b + 1) * factorial(a + b + c + 3),
    )


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable all checks.")
    with Path(__file__).with_name("nodes.csv").open() as stream:
        nodes = [
            tuple(Fraction(r[k]) for k in ("x", "y", "z", "volume_weight"))
            for r in csv.DictReader(stream)
        ]
    assert len(nodes) == len(set(nodes)) == 30
    assert all(
        0 < z < 1 and max(abs(x), abs(y)) < 1 - z and w > 0 for x, y, z, w in nodes
    )
    transforms = set()
    for swap, sx, sy in product((False, True), (-1, 1), (-1, 1)):
        transformed = {
            (sx * (y if swap else x), sy * (x if swap else y), z, w)
            for x, y, z, w in nodes
        }
        if transformed == set(nodes):
            transforms.add((swap, sx, sy))
    assert transforms == {(False, 1, 1), (True, 1, 1), (False, -1, -1), (True, -1, -1)}
    exponents = [
        (a, b, c) for a in range(8) for b in range(8 - a) for c in range(8 - a - b)
    ]
    exact = [moment(*m) for m in exponents]
    measured = [
        sum(w * x**a * y**b * z**c for x, y, z, w in nodes) for a, b, c in exponents
    ]
    max_error = max(abs(q - t) for q, t in zip(measured, exact))
    assert len(exponents) == 120 and max_error < Fraction(1, 10**22)
    generator = random.Random(599622)
    random_error = Fraction(0)
    for _ in range(32):
        coeff = [generator.randint(-12, 12) for _ in exponents]
        observed = sum(
            w * sum(h * x**a * y**b * z**c for h, (a, b, c) in zip(coeff, exponents))
            for x, y, z, w in nodes
        )
        expected = sum(a * b for a, b in zip(coeff, exact))
        random_error = max(random_error, abs(observed - expected))
    assert random_error < Fraction(1, 10**21)
    eighth_error = abs(sum(w * z**8 for x, y, z, w in nodes) - moment(0, 0, 8))
    assert eighth_error > Fraction(1, 10**10)
    print(
        f"{len(nodes)} nodes. Max error on 120 monomials: {float(max_error):.5g}. Max error on 32 seeded polynomials: {float(random_error):.5g}."
    )
    print(
        f"Two diagonal mirrors and a half-turn in the rounded table. Degree-eight z^8 error: {float(eighth_error):.7g}."
    )


if __name__ == "__main__":
    main()
