"""Check the modified raw gates and exact local-Z witnesses for one and two steps."""

import argparse
import json
import re
import sys
from collections import defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
from math import cos, prod, sin

from make_input import DESTINATION, MODEL, SOURCE, SOURCE_HASH, second_resonance

sys.path.insert(0, str(MODEL / "connectivity" / "sampling"))
from sample_connectivity import State, parse_rotations, wire_order


def raw_rotations(case):
    """Apply the CNOT action to X and Z generators in listed circuit order."""
    identity = [1 << q for q in range(case["qubits"])]
    x_image, z_image = identity.copy(), identity.copy()
    rotations = []
    for label, *args in case["trotter_step"]:
        if label == "cx":
            control, target = args
            x_image[control] ^= x_image[target]
            z_image[target] ^= z_image[control]
            continue
        axis = "X" if label in {"rx", "xx"} else "Z"
        image = x_image if axis == "X" else z_image
        mask = 0
        for q in args[:-1]:
            mask ^= image[q]
        rotations.append((label, axis, mask, args[-1]))
    assert x_image == z_image == identity

    # The partition-B stars can pass through the partition-B plaquettes to
    # close the step as Z_B. They meet the next step's opening Z rotations.
    last_matter = max(i for i, term in enumerate(rotations) if term[0] == "rx")
    tail = rotations[last_matter + 1 :]
    assert {label for label, _, _, _ in tail} == {"z1", "zz", "xx"}
    assert all(
        (a & b).bit_count() % 2 == 0
        for _, x, a, _ in tail
        for _, z, b, _ in tail
        if x == "X" and z == "Z"
    )
    return rotations


def check_geometric_terms(case, raw):
    width, height = case["lattice_sites"]
    stars = defaultdict(int)
    by_label = {}
    for q, link in enumerate(case["qubit_links"]):
        direction, x, y = re.fullmatch(r"([hv])\((\d+),(\d+)\)", link).groups()
        x, y = int(x), int(y)
        bit = by_label[link] = 1 << q
        stars[(x, y)] |= bit
        stars[(x + (direction == "h"), y + (direction == "v"))] |= bit
    static = {tuple(charge) for charge in case["static_charges"]}
    assert len(stars) == width * height == 30
    expected_stars = {
        (mask, (-1 if v in static else 1) * case["params"]["J_s"])
        for v, mask in stars.items()
    }
    compiled_stars = {
        (mask, theta) for name, _, mask, theta in raw if name in {"zz", "z1"}
    }
    assert compiled_stars == expected_stars
    occupied = sum(1 << q for q in case["string_qubits"])
    assert {
        v for v, star in stars.items() if (star & occupied).bit_count() % 2
    } == static
    expected_loops = {
        by_label[f"h({x},{y})"]
        | by_label[f"h({x},{y + 1})"]
        | by_label[f"v({x},{y})"]
        | by_label[f"v({x + 1},{y})"]
        for x in range(width - 1)
        for y in range(height - 1)
    }
    assert expected_loops == {mask for name, _, mask, _ in raw if name == "xx"}
    assert all(
        (mask & star).bit_count() % 2 == 0
        for mask in expected_loops
        for star in stars.values()
    )
    for label, field in (("rz", "h_E"), ("rx", "h_M")):
        assert {(mask, theta) for name, _, mask, theta in raw if name == label} == {
            (1 << q, case["params"][field]) for q in range(case["qubits"])
        }


def polar_branch(terms, mask, angle, axis):
    """Return the Pauli expansion of U† O U in X^x Z^z order."""
    expanded = defaultdict(complex)
    for (x, z), weight in terms.items():
        opposite = z if axis == "X" else x
        if (mask & opposite).bit_count() % 2 == 0:
            expanded[x, z] += weight
            continue
        expanded[x, z] += cos(2 * angle) * weight
        if axis == "X":
            expanded[x ^ mask, z] -= 1j * sin(2 * angle) * weight
        else:
            expanded[x, z ^ mask] += 1j * sin(2 * angle) * weight
    return expanded


def exact_link_witnesses(case, raw, probes):
    dt = float(Fraction(case["params"]["dt"]))
    rotations = [(axis, mask, theta * dt) for _, axis, mask, theta in raw]
    x_layer = [(mask, angle) for axis, mask, angle in rotations if axis == "X"]
    z_layer = [(mask, angle) for axis, mask, angle in rotations if axis == "Z"]
    initial = sum(1 << q for q in case["string_qubits"])

    @cache
    def lookup(z):
        active = [
            (mask, cos(2 * theta), -1j * sin(2 * theta))
            for mask, theta in x_layer
            if (mask & z).bit_count() % 2
        ]
        pivots = {}
        kernel = []
        for i, (mask, _, _) in enumerate(active):
            selector = 1 << i
            while mask:
                j = mask.bit_length() - 1
                if j not in pivots:
                    pivots[j] = (mask, selector)
                    break
                other, witness = pivots[j]
                mask ^= other
                selector ^= witness
            if not mask:
                kernel.append(selector)
        return active, pivots, kernel

    def initial_expectation(x, z):
        active, pivots, kernel = lookup(z)
        selector = 0
        while x:
            j = x.bit_length() - 1
            if j not in pivots:
                return 0.0
            mask, witness = pivots[j]
            x ^= mask
            selector ^= witness
        solutions = [selector]
        for witness in kernel:
            solutions.extend([word ^ witness for word in solutions])
        value = sum(
            prod(s if word >> q & 1 else c for q, (_, c, s) in enumerate(active))
            for word in solutions
        )
        return (-1) ** ((initial & z).bit_count() % 2) * value

    results = {1: {}, 2: {}}
    for label in probes:
        q = case["qubit_links"].index(label)
        z = 1 << q
        results[1][label] = float((1 - initial_expectation(0, z).real) / 2)
        propagated = {(0, z): 1.0}
        for mask, theta in x_layer:
            propagated = polar_branch(propagated, mask, theta, "X")
        for mask, theta in z_layer:
            propagated = polar_branch(propagated, mask, theta, "Z")
        expectation = sum(
            weight * initial_expectation(x, z) for (x, z), weight in propagated.items()
        )
        assert abs(expectation.imag) < 1e-13 and abs(expectation.real) <= 1 + 1e-13
        results[2][label] = float((1 - expectation.real) / 2)
    return results


def physical_mps_probes(case, probes):
    sites = wire_order(case["qubit_links"], "column")
    positions = {q: i for i, q in enumerate(sites)}
    state = State([q in case["string_qubits"] for q in sites], 96, 1e-13)
    layers = parse_rotations(case)
    dt = float(Fraction(case["params"]["dt"]))
    for axis in layers:
        positions_and_angles = [
            (tuple(sorted(positions[q] for q in support)), theta)
            for support, theta in layers[axis]
        ]
        layers[axis] = sorted(
            positions_and_angles, key=lambda pair: (len(pair[0]) > 1, pair[0])
        )
    output = {}
    for step, kinds in ((1, "X"), (2, "ZX")):
        for axis in kinds:
            for support, theta in layers[axis]:
                state.gate(support, theta * dt, axis)
        marginals = {}
        for label in probes:
            projected, norm = state.observe(
                [(positions[case["qubit_links"].index(label)],)]
            )
            marginals[label] = projected / norm
        output[step] = marginals
    return output


def run_checks(raw_only=False):
    source_bytes = SOURCE.read_bytes()
    assert sha256(source_bytes).hexdigest() == SOURCE_HASH
    original = json.loads(source_bytes)
    derived = json.loads(DESTINATION.read_bytes())
    assert derived == second_resonance(original)
    differing = [
        (a, b)
        for a, b in zip(original["trotter_step"], derived["trotter_step"], strict=True)
        if a != b
    ]
    assert len(differing) == 30
    assert all(
        a[0] in {"z1", "zz"} and a[:-1] == b[:-1] and 2 * a[-1] == b[-1]
        for a, b in differing
    )

    probes = ("h(0,0)", "v(0,0)", "h(2,2)")
    results = {}
    for case in (original, derived):
        raw = raw_rotations(case)
        check_geometric_terms(case, raw)
        results[f"J_s={case['params']['J_s']}"] = exact_link_witnesses(
            case, raw, probes
        )
    assert results["J_s=2"][1] == results["J_s=4"][1]
    assert abs(results["J_s=2"][2]["v(0,0)"] - results["J_s=4"][2]["v(0,0)"]) > 0.01

    report = {
        "source_sha256": SOURCE_HASH,
        "changed_star_gates": len(differing),
        "exact_physical_link_marginals": results,
    }
    if not raw_only:
        mps = physical_mps_probes(derived, probes)
        discrepancies = {
            step: max(abs(mps[step][q] - results["J_s=4"][step][q]) for q in probes)
            for step in mps
        }
        assert discrepancies[1] < 5e-12 and discrepancies[2] < 5e-5
        report["J_s=4_column_cap96_marginals"] = mps
        report["max_absolute_discrepancy"] = discrepancies
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--raw-only", action="store_true", help="Skip the physical MPS check."
    )
    args = parser.parse_args()
    print(json.dumps(run_checks(args.raw_only), indent=2))


if __name__ == "__main__":
    main()
