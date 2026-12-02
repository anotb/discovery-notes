"""Exact fixed-charge readout and lower-bound witnesses on the full 190-dimensional space."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if __name__ == "__main__" and not __debug__:
    raise RuntimeError("Enable Python assertions to verify the certificates.")


def block_actions(terms, basis, scheme):
    """A local factor's actions on all bit strings in one spin block, scaled by 12."""
    result = {}
    for label in terms:
        for mask in basis:
            actions = [(mask, 1)]
            if scheme == "tilt":
                if len(label) == 1:
                    # D lift in the local order (filled orbital, hole).
                    entries, scale = ((0, 8), (8, 12)), 1
                else:
                    # For F_ij multiply the two matrices [[0,2],[2,3]] and scale.
                    entries, scale = ((0, 2), (2, 3)), 3
                for i in label:
                    bit = 1 << i
                    following = []
                    for state, coeff in actions:
                        old = int(bool(state & bit))
                        for new in (0, 1):
                            w = entries[new][old]
                            if w:
                                target = state if old == new else state ^ bit
                                following.append((target, w * coeff))
                    actions = following
                actions = [(state, coeff * scale) for state, coeff in actions]
            elif len(label) == 1:
                actions = [(mask, 12)] if mask & (1 << label[0]) else []
            else:
                a, b = label
                flips = (1 << a) | (1 << b)
                # X_a X_b swaps the two bits. Y_a Y_b has an extra minus sign
                # only when both bits were equal. We use the same phase on both sites.
                sign = -1 if scheme == "Y" and (mask & flips).bit_count() != 1 else 1
                actions = [(mask ^ flips, 12 * sign)]
            result[label, mask] = actions
    return result


def build(matrix):
    states = [((1 << a) | (1 << b)) for a, b in combinations(range(20), 2)]
    split = [(s & 1023, s >> 10) for s in states]
    idx = {ab: i for i, ab in enumerate(split)}
    up_count = [a.bit_count() for a, b in split]
    terms = []
    expected = {}
    labels = [(i,) for i in range(10)] + list(combinations(range(10), 2))
    for left in labels:
        for right in labels:
            i, j = 10 * left[0] + right[0], 10 * left[-1] + right[-1]
            energy = matrix[i][j]
            # The denominator is the projector onto one hole per block.
            population = int(len(left) == len(right) == 1)
            if energy or population:
                terms.append((left, right, energy, population))
    for i, (a, b) in enumerate(split):
        if a.bit_count() != 1:
            continue
        for j, (c, d) in enumerate(split):
            if c.bit_count() != 1:
                continue
            entry = matrix[10 * (a.bit_length() - 1) + b.bit_length() - 1][
                10 * (c.bit_length() - 1) + d.bit_length() - 1
            ]
            expected[i, j] = (entry, int(i == j))
    return split, idx, up_count, labels, terms, expected


def verify_measurements(matrix):
    split, idx, up_count, labels, terms, target = build(matrix)
    masks = sorted({x for pair in split for x in pair})
    actions = {s: block_actions(labels, masks, s) for s in ("tilt", "X", "Y")}
    # Pauli-5 averages XX and YX only on terms containing F in both blocks.
    lifted = {name: {} for name in ("tilt", "pauli4", "pauli5")}
    for left, right, energy, population in terms:
        for name in lifted:
            for j, (a, b) in enumerate(split):
                if name == "tilt":
                    aa = actions["tilt"][left, a]
                    bb = actions["tilt"][right, b]
                else:
                    aa = actions["X"][left, a]
                    bb = actions["X"][right, b]
                    if name == "pauli5" and len(left) == len(right) == 2:
                        yy = actions["Y"][left, a]
                        assert len(aa) == len(yy) == 1 and aa[0][0] == yy[0][0]
                        aa = [(aa[0][0], (aa[0][1] + yy[0][1]) // 2)]
                for c, u in aa:
                    for d, v in bb:
                        i = idx.get((c, d))
                        if i is None:
                            continue
                        x, y = lifted[name].get((i, j), (0, 0))
                        lifted[name][i, j] = (
                            x + u * v * energy,
                            y + u * v * population,
                        )
    mismatches = {
        name: 0 for name in ("tilt_dephased", "tilt_cycle", "pauli4_dephased", "pauli5")
    }
    raw_cross = {name: 0 for name in lifted}
    for i in range(190):
        for j in range(190):
            expected = tuple(x * 144 for x in target.get((i, j), (0, 0)))
            delta = up_count[i] - up_count[j]
            for name, test in (
                ("tilt", "tilt_dephased"),
                ("pauli4", "pauli4_dephased"),
            ):
                if not delta:
                    mismatches[test] += lifted[name].get((i, j), (0, 0)) != expected
            # Average phases 0, 2*pi/3, 4*pi/3: root-of-unity sum is zero when
            # delta=+/-1 or +/-2, and is one after division by 3 when delta=0.
            observed = lifted["tilt"].get((i, j), (0, 0)) if delta % 3 == 0 else (0, 0)
            mismatches["tilt_cycle"] += observed != expected
            mismatches["pauli5"] += lifted["pauli5"].get((i, j), (0, 0)) != expected
            if delta:
                for name in lifted:
                    raw_cross[name] += lifted[name].get((i, j), (0, 0)) != (0, 0)
    assert not any(mismatches.values()) and raw_cross["tilt"] and raw_cross["pauli4"]
    return dict(
        full_total_charge_dimension=len(idx),
        mismatched_energy_or_population_entries=mismatches,
        uncancelled_cross_sector_entries=raw_cross,
    )


def lower(matrix, scale):
    covered = Counter()
    rectangles = 0
    for a, b in combinations(range(10), 2):
        for c, d in combinations(range(10), 2):
            x = matrix[10 * a + c][10 * b + d]
            assert x == matrix[10 * a + d][10 * b + c]
            if x:
                rectangles += 1
                covered.update((i, j) for i in (a, b) for j in (c, d))
    assert len(covered) == 100 and min(covered.values()) == 5
    diagonal = [matrix[i][i] for i in (0, 1, 10, 11)]
    zz = Fraction(diagonal[0] - diagonal[1] - diagonal[2] + diagonal[3], 4 * scale)
    assert zz == Fraction("1.79945150754639917")
    basis = [0, 1, 10, 11]
    terms = {}
    for pauli in ("XX", "XZ", "ZX", "ZZ"):
        mask = 2 * (pauli[0] == "X") + (pauli[1] == "X")
        total = 0
        for i in range(4):
            zsign = ((i // 2) * (pauli[0] == "Z") + (i % 2) * (pauli[1] == "Z")) % 2
            total += (-1) ** zsign * matrix[basis[i]][basis[i ^ mask]]
        terms[pauli] = Fraction(total, 4 * scale)
    assert all(terms.values()) and terms["ZZ"] == zz
    return dict(
        active_rectangles=rectangles,
        covered_cross_pairs=len(covered),
        least_rectangles_per_pair=min(covered.values()),
        logical_ZZ_hartree=str(zz),
        four_pauli_correlations_hartree={
            key: str(value) for key, value in terms.items()
        },
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--hcl-package", type=Path, default=HERE.parent.parent)
    p.add_argument("--output", type=Path)
    a = p.parse_args()
    sys.path.insert(0, str(a.hcl_package))
    from four_pauli import DEFAULT_SOURCE, project_source

    matrix, scale = project_source(DEFAULT_SOURCE)
    result = verify_measurements(matrix) | lower(matrix, scale)
    s = json.dumps(result, indent=2)
    print(s)
    if a.output:
        a.output.write_text(s + "\n", encoding="utf-8")
