"""Prove that an exact positive degree-seven rule lies within the stated tolerance of nodes.csv.

Uses Arb (python-flint) for outward-rounded residuals, Jacobians and a
contraction argument. All initial and fixed parameter strings are decimal.
"""

import csv
import json
from itertools import product
from math import factorial
from pathlib import Path

from flint import arb, arb_mat, ctx

HERE = Path(__file__).resolve().parent
ctx.prec = 256
ctx.threads = 1


def load_parameters():
    data = json.loads((HERE / "rule.json").read_text())
    orbits = data["orbits"]
    assert data["degree"] == 7
    names = [kind for kind, _ in orbits]
    assert {name: names.count(name) for name in set(names)} == {
        "axis": 2,
        "diagonal": 5,
        "antidiagonal": 5,
        "four": 2,
    }
    parameters, slots = [], []
    for kind, values in orbits:
        t = len(parameters)
        parameters.extend(arb(v) for v in values)
        if kind == "axis":
            assert len(values) == 2
            slots.extend([(t, 0), (t, 0), (t, 1), (t + 1, 1)])
        elif kind in ("diagonal", "antidiagonal"):
            assert len(values) == 3
            sign = 1 if kind == "diagonal" else -1
            for side in (1, -1):
                slots.extend([(t, side), (t, sign * side), (t + 1, 1), (t + 2, 0.5)])
        elif kind == "four":
            assert len(values) == 4
            for a, b in ((t, t + 1), (t + 1, t)):
                for side in (1, -1):
                    slots.extend([(a, side), (b, side), (t + 2, 1), (t + 3, 0.25)])
    free = [
        j for j in range(len(parameters)) if j not in data["fixed_parameter_indices"]
    ]
    assert len(parameters) == 42 and len(free) == 40
    transform = arb_mat([[scale if i == j else 0 for j in free] for i, scale in slots])
    return parameters, free, slots, transform


def expand(parameters, slots):
    return [scale * parameters[i] for i, scale in slots]


def target(a, b, c):
    """Exact monomial integral for the probability-normalized volume measure."""
    if a % 2 or b % 2:
        return arb(0)
    numerator = 3 * factorial(a + b + 2) * factorial(c)
    denominator = (a + 1) * (b + 1) * factorial(a + b + c + 3)
    return arb(numerator) / denominator


def system(values, powers):
    # Local coordinates (u,v,z) map to (x,y,z)=((1-z)u,(1-z)v,z).
    residual = [-target(a, b, c) for a, b, c in powers]
    jacobian = [[arb(0) for _ in values] for _ in powers]
    for i in range(0, len(values), 4):
        u, v, z, w = values[i : i + 4]
        U, V, Z, H = [[base**k for k in range(8)] for base in (u, v, z, 1 - z)]
        for j, (a, b, c) in enumerate(powers):
            k = a + b
            mon = U[a] * V[b] * Z[c] * H[k]
            residual[j] += w * mon
            deriv_z = c * Z[c - 1] * H[k] if c else arb(0)
            if k:
                deriv_z -= k * Z[c] * H[k - 1]
            jacobian[j][i : i + 4] = [
                w * a * U[max(0, a - 1)] * V[b] * Z[c] * H[k],
                w * b * U[a] * V[max(0, b - 1)] * Z[c] * H[k],
                w * U[a] * V[b] * deriv_z,
                mon,
            ]
    return arb_mat([[v] for v in residual]), arb_mat(jacobian)


def verify():
    if not __debug__:
        raise RuntimeError("Run without -O; assertions are the certificate checks.")
    parameters, free, slots, transform = load_parameters()
    all_monomials = [
        (a, b, c) for a in range(8) for b in range(8 - a) for c in range(8 - a - b)
    ]
    independent = [m for m in all_monomials if m[0] >= m[1] and (m[0] + m[1]) % 2 == 0]
    assert len(all_monomials) == 120 and len(independent) == len(free)

    def reduced(q):
        f, j = system(expand(q, slots), independent)
        return f, j * transform

    # The nonfixed coordinates of the midpoint are exact dyadic numbers.
    for _ in range(4):
        f, j = reduced(parameters)
        step = j.solve(f)
        for k, index in enumerate(free):
            parameters[index] = (parameters[index] - step[k, 0]).mid()
    f0, j0 = reduced(parameters)
    inverse = j0.inv().mid()
    correction = inverse * f0
    radius = arb(1) / 2**100
    box = parameters.copy()
    for i in free:
        box[i] += arb(0, radius)
    _, derivative = reduced(box)
    n = len(free)
    identity = arb_mat([[int(i == j) for j in range(n)] for i in range(n)])
    error = identity - inverse * derivative
    qbound = max(
        sum((abs(error[i, j]).abs_upper() for j in range(n)), arb(0)) for i in range(n)
    )
    etabound = max(abs(correction[i, 0]).abs_upper() for i in range(n))
    assert qbound < 1 and etabound + radius * qbound < radius

    full = expand(box, slots)
    all_residuals, _ = system(full, all_monomials)
    assert all(all_residuals[i, 0].contains(0) for i in range(120))
    nodes = [
        ((1 - z) * u, (1 - z) * v, z, 4 * w / 3)
        for u, v, z, w in (full[i : i + 4] for i in range(0, len(full), 4))
    ]
    assert len(nodes) == 30
    weight = min(w.lower() for x, y, z, w in nodes)
    gap = min(
        min(
            z.lower(),
            (1 - z).lower(),
            (1 - z - abs(x)).lower(),
            (1 - z - abs(y)).lower(),
        )
        for x, y, z, w in nodes
    )
    sep = min(
        max(abs(a - b).abs_lower() for a, b in zip(left[:3], right[:3]))
        for i, left in enumerate(nodes)
        for right in nodes[:i]
    )
    assert weight > 0 and gap > 0 and sep > 0
    for swap, sx, sy in product((False, True), (-1, 1), (-1, 1)):
        if sx == sy:
            continue  # Identity, half-turn and the two diagonal mirrors are enforced.
        transformed = [
            (sx * (y if swap else x), sy * (x if swap else y), z, w)
            for x, y, z, w in nodes
        ]
        assert any(
            all(
                any(not (a - b).contains(0) for a, b in zip(node, other))
                for other in nodes
            )
            for node in transformed
        )
    degree_eight_error = abs(
        sum(w * z**8 for x, y, z, w in nodes) - arb(4) / 3 * target(0, 0, 8)
    )
    assert degree_eight_error > arb("1e-10")
    with (HERE / "nodes.csv").open() as stream:
        rounded = [
            [arb(row[key]) for key in ("x", "y", "z", "volume_weight")]
            for row in csv.DictReader(stream)
        ]
    assert len(rounded) == len(nodes)
    assert all(
        abs(a - b) < arb("5.1e-25")
        for left, right in zip(nodes, rounded)
        for a, b in zip(left, right)
    )
    print(
        "Certified 30 distinct positive interior nodes, two diagonal mirrors and a half-turn, 40 independent equations, 120 moment checks."
    )
    print("Contraction bound", qbound, "\nNewton correction bound", etabound)
    print(
        "Minimum volume weight",
        weight,
        "\nminimum facet slack",
        gap,
        "\nminimum L-infinity separation",
        sep,
    )


if __name__ == "__main__":
    verify()
