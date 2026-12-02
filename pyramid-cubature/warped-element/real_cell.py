"""Tighten an actual cell's scalar stiffness enclosure on a dyadic base partition."""

import json
from pathlib import Path
from fractions import Fraction as Q
from bracket import geometry, bilinear, CORNERS, cell_energy, bracket


def value(poly, u, v):
    return sum(z * u**i * v**j for (i, j), z in poly.items())


def enclose(vertices, n=3, relative=Q(1, 1000000)):
    den, _, _, _, _, fluct = geometry(vertices)
    mat = [[Q(i == j) for j in range(3)] for i in range(3)]
    g2 = bracket(vertices, 2)["gauss"]
    unit = g2 / 2**62
    lower = upper = leaves = 0
    queue = [(0, 0, 1)]
    while queue:
        i, j, size = queue.pop()
        corners = [
            (Q(-size + 2 * i + 1 + x, size), Q(-size + 2 * j + 1 + y, size))
            for x, y in CORNERS
        ]
        D = [value(den, u, v) for u, v in corners]
        N = [bilinear([value(q, u, v) for u, v in corners]) for q in fluct]
        _, low, high = cell_energy(bilinear(D), min(D), max(D), N, n, mat)
        if high - low > relative * low:
            if size >= 2**12:
                raise ArithmeticError("Subdivision limit reached before tolerance")
            queue.extend(
                (2 * i + a, 2 * j + b, 2 * size) for a in range(2) for b in range(2)
            )
            continue
        # Sum outward-rounded integer multiples of one common unit.
        lower += low // (size**2 * unit)
        upper += -((-high) // (size**2 * unit))
        leaves += 1
    return 100 * (1 - g2 / (lower * unit)), 100 * (1 - g2 / (upper * unit)), leaves


if __name__ == "__main__":
    cells = json.loads(
        Path(__file__).with_name("cell-16221.json").read_text(), parse_float=str
    )
    lo, hi, leaves = enclose(cells)
    assert Q("26.47761") < lo <= hi < Q("26.47763")
    print(f"Accepted {leaves} base patches.")
    print(
        f"Maximum relative energy underestimated by 2 x 2 Gauss: {float(lo):.9f}% to {float(hi):.9f}%."
    )
