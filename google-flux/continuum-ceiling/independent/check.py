# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Rigorous all-time envelope for the six-face vacuum sector, with only python-flint."""

import json
from collections import Counter
from itertools import pairwise, product
from pathlib import Path

from flint import acb, arb, arb_mat, ctx, fmpz_mat, fmpz_mod_poly_ctx, fmpz_poly

if not __debug__:
    raise RuntimeError("Run without -O so the certificate assertions are enabled.")


def simple_cycle_through_both(edges):
    start, finish = (0, 1), (3, 1)

    def paths(current, path):
        if current == finish:
            yield path - {start, finish}
            return
        for edge in edges:
            if current in edge:
                for other in edge:
                    if other not in path:
                        yield from paths(other, path | {other})

    routes = list(paths(start, {start}))
    return any(p.isdisjoint(q) for p, q in product(routes, repeat=2))


def grid():
    # Cartesian vertices and undirected unit edges; neither packing nor bit order uses device labels.
    faces = []
    for y in range(2):
        for x in range(3):
            a, b, c, d = (x, y), (x + 1, y), (x + 1, y + 1), (x, y + 1)
            faces.append(
                {tuple(sorted(pair)) for pair in [(a, b), (b, c), (c, d), (d, a)]}
            )
    assert len(set.union(*faces)) == 17
    words, accepts = [], []
    for mask in range(64):
        occ = set()
        for i, face in enumerate(faces):
            if mask >> i & 1:
                occ ^= face
        assert all(
            k % 2 == 0 for k in Counter(v for edge in occ for v in edge).values()
        )
        words.append(frozenset(occ))
        reached = {(0, 1)}
        while True:
            new = reached | {v for e in occ if not reached.isdisjoint(e) for v in e}
            if new == reached:
                break
            reached = new
        accepts.append((3, 1) in reached)
    assert len(set(words)) == 64 and min(len(w) for w in words if w) == 4
    assert len(words) == 2 ** (17 - 12 + 1)
    cycles = [simple_cycle_through_both(word) for word in words]
    assert (sum(accepts), sum(cycles)) == (27, 17)
    assert all(not c or a for c, a in zip(cycles, accepts))
    return words, accepts


def reflect(mask, h, v):
    return sum(
        1 << ((2 - x if h else x) + 3 * (1 - y if v else y))
        for x in range(3)
        for y in range(2)
        if mask >> (x + 3 * y) & 1
    )


def restricted_matrix(words, accepts):
    orbits = sorted(
        {
            tuple(sorted({reflect(m, h, v) for h, v in product(range(2), repeat=2)}))
            for m in range(64)
        }
    )
    where = {m: i for i, members in enumerate(orbits) for m in members}

    def row(m):
        terms = [0] * len(orbits)
        terms[where[m]] = 14 * len(words[m])  # 5 times the Hamiltonian
        for i in range(6):
            terms[where[m ^ (1 << i)]] -= 5
        return terms

    for o in orbits:
        assert all(accepts[m] == accepts[o[0]] and row(m) == row(o[0]) for m in o)
    matrix = fmpz_mat([row(o[0]) for o in orbits])
    assert all(
        len(o) * matrix[i, j] == len(q) * matrix[j, i]
        for i, o in enumerate(orbits)
        for j, q in enumerate(orbits)
    )
    return orbits, matrix


def enclosure(v, scale=10**15):
    return [
        int((v.lower() * scale).floor().unique_fmpz()),
        int((v.upper() * scale).ceil().unique_fmpz()),
    ]


def exact_notebook_theta():
    # The notebook minimizes -12 sin(t) - (7/5)(14 cos(t) + 17 cos(t)^2).
    p = fmpz_poly([-15, 168, 0, -70, 15])
    candidates = [
        z.real for z, m in p.complex_roots() if z.imag.is_zero() and 0 < z.real < 1
    ]
    assert len(candidates) == 1 and p(0) < 0 < p(1)
    return 2 * candidates[0].atan()


def sharp_supremum(gram, polynomial):
    # Use two square-free prime reductions independent of the full-basis verifier.
    for prime, degrees in [(53, [24]), (521, [1, 23])]:
        factors = fmpz_mod_poly_ctx(prime)(polynomial.coeffs()).factor()[1]
        assert all(m == 1 for f, m in factors)
        assert sorted(f.degree() for f, m in factors) == degrees
    n = len(gram)
    # A real sign improvement is a way to FIND a candidate. The determinant
    # tests below decide validity independently of that search strategy.
    signs = [1 if g.mid() >= 0 else -1 for g in gram[0]]
    for _ in range(20):
        previous = list(signs)
        for i in range(n):
            gain = sum(gram[i][j] * signs[j] for j in range(n) if i != j)
            signs[i] = 1 if gain > 0 else -1
        if previous == signs:
            break
    dual = [s * sum(c * g for c, g in zip(signs, row)) for s, row in zip(signs, gram)]
    slack = [
        [(dual[i] if i == j else 0) - gram[i][j] for j in range(n)] for i in range(n)
    ]
    # The leading n-1 block is positive definite by Sylvester's criterion;
    # the exact algebraic null vector `signs` has nonzero final coordinate.
    for r in range(1, n):
        assert arb_mat([row[:r] for row in slack[:r]]).det() > 0
    val = sum(dual)
    assert val > 0
    return val, signs


def check_angle(theta_text):
    ctx.prec = 768
    words, accepts = grid()
    orbits, H = restricted_matrix(words, accepts)
    roots = H.charpoly().complex_roots()
    assert len(roots) == len(orbits) and all(
        k == 1 and z.imag.is_zero() for z, k in roots
    )
    vals = sorted([z.real for z, k in roots], key=float)
    assert all(a < b for a, b in pairwise(vals))
    dim = len(orbits)
    M = arb_mat(H)
    I = arb_mat(fmpz_mat([[int(i == j) for j in range(dim)] for i in range(dim)]))
    sharp = theta_text == "exact_notebook_minimum"
    theta = exact_notebook_theta() if sharp else arb(theta_text)
    s, c = (theta / 2).sin_cos()
    u = [c ** (6 - m.bit_count()) * s ** m.bit_count() for m in range(64)]
    psi = arb_mat([[u[o[0]]] for o in orbits])
    # u is the common amplitude at each word of one orbit.
    envelopes = [arb(0) for o in orbits]
    recombined = [arb(0) for o in orbits]
    projected = []
    for i, lam in enumerate(vals):
        vector = psi
        for j, other in enumerate(vals):
            if i != j:
                vector = ((M - I * other) * vector) / (lam - other)
        column = [vector[k, 0] for k in range(dim)]
        projected.append(column)
        for k, amp in enumerate(column):
            envelopes[k] += abs(amp)
            recombined[k] += amp
    assert all((total - psi[k, 0]).contains(0) for k, total in enumerate(recombined))
    good = [k for k, o in enumerate(orbits) if accepts[o[0]]]

    def p(amps, indices):
        return sum(len(orbits[k]) * abs(amps[k]) ** 2 for k in indices)

    coordinate_bound = p(envelopes, good)
    gram = [
        [sum(len(orbits[k]) * vi[k] * vj[k] for k in good) for vj in projected]
        for vi in projected
    ]
    gram_bound = sum(abs(v) for row in gram for v in row)
    A = gram_bound.sqrt()
    continuous = p(
        [
            sum(acb(0, -e * arb(27) / 50).exp() * v[j] for e, v in zip(vals, projected))
            for j in range(dim)
        ],
        good,
    )
    ground_overlap = p(projected[0], range(dim))
    ground_event = p(projected[0], good) / ground_overlap
    dt = arb(3) / 10
    s, c = dt.sin_cos()
    phases = [acb(0, -dt * 14 * len(w) / 5).exp() for w in words]

    def digital_amplitude(field_first):
        vec = [acb(x) for x in u]
        for _ in range(9):
            if field_first:
                vec = [z * a for z, a in zip(phases, vec)]
            for i in range(6):
                vec = [c * a + acb(0, s) * vec[m ^ (1 << i)] for m, a in enumerate(vec)]
            if not field_first:
                vec = [z * a for z, a in zip(phases, vec)]
        assert sum(abs(a) ** 2 for a in vec).contains(1)
        return sum(abs(a) ** 2 for a, b in zip(vec, accepts) if b).sqrt()

    D = digital_amplitude(False)
    D_reverse = digital_amplitude(True)
    assert coordinate_bound >= gram_bound and D > 0 and D_reverse > 0
    result = {
        "scale": 10**15,
        "graph_event_count": sum(accepts),
        "symmetric_dimension": dim,
        "angle": theta_text,
        "projected_eigenvalues": len(vals),
        "ground_fidelity_squared": enclosure(ground_overlap),
        "ground_event_probability": enclosure(ground_event),
        "coordinate_all_time_upper": enclosure(coordinate_bound)[1],
        "center_all_time_upper": enclosure(A * A)[1],
        "center_t2.7": enclosure(continuous),
        "center_digital_t2.7": enclosure(D * D),
        "center_field_first_digital_t2.7": enclosure(D_reverse**2),
        "angle_ranges": [],
    }
    if sharp:
        supremum, signs = sharp_supremum(gram, H.charpoly())
        assert 643 * supremum < D**2 < 644 * supremum
        result["sharp"] = {
            "scale": 10**24,
            "supremum": enclosure(supremum, 10**24),
            "digital_to_supremum_ratio": enclosure(D**2 / supremum, 10**24),
            "theta": enclosure(theta, 10**24),
            "signs_in_increasing_energy_order": signs,
            "irreducible_mod": 53,
            "degree_1_and_23_mod": 521,
        }
    for radius in [arb(1) / 10**5, arb(1) / 2000]:
        # The WALA curve has ||d psi /d theta|| = sqrt(6)/2. Both dynamics are unitary.
        eps = arb(6).sqrt() * radius / 2
        result["angle_ranges"].append(
            {
                "radius": str(float(radius)),
                "continuous_upper": enclosure((A + eps) ** 2)[1],
                "digital_lower": enclosure((D - eps) ** 2)[0],
                "field_first_digital_lower": enclosure((D_reverse - eps) ** 2)[0],
                "integer_ratio_lower": enclosure(((D - eps) / (A + eps)) ** 2, 1)[0],
                "field_first_integer_ratio_lower": enclosure(
                    ((D_reverse - eps) / (A + eps)) ** 2, 1
                )[0],
            }
        )
    return result


def main():
    references = [
        check_angle(a) for a in ["exact_notebook_minimum", "0.17868203", "0.17832413"]
    ]
    # Radius exactly 0.00001 about a spacing of exactly 0.00002 radians.
    # Adjacent verified intervals share an endpoint.
    mesh = [
        check_angle(f"0.{i:06d}")["angle_ranges"][0] for i in range(178320, 178701, 20)
    ]
    upper = max(x["continuous_upper"] for x in mesh)
    lower = min(x["digital_lower"] for x in mesh)
    reverse_lower = min(x["field_first_digital_lower"] for x in mesh)
    assert lower > 630 * upper and reverse_lower > 475 * upper
    result = {
        "references": references,
        "continuous_angle_interval": {
            "range": ["0.178310", "0.178710"],
            "equal_cells": len(mesh),
            "scale": 10**15,
            "continuous_upper": upper,
            "digital_lower": lower,
            "field_first_digital_lower": reverse_lower,
            "integer_ratio_lower": lower // upper,
            "field_first_integer_ratio_lower": reverse_lower // upper,
        },
    }
    dest = Path(__file__).with_name("results.json")
    dest.write_text(json.dumps(result, indent=2) + "\n")
    print(dest.read_text())


if __name__ == "__main__":
    main()
