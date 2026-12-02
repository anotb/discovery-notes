"""Certify the local-Pauli templates and product-basis rank obstructions for HCl."""

from collections import defaultdict
from itertools import product
from pathlib import Path
import sys

from flint import nmod_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from four_pauli import project_source, extract_scores, DEFAULT_SOURCE


def local_words(orbitals):
    # Each word is the degree-ten Pauli component of the corresponding sector
    # operator, scaled by 2^10. Every lower-degree term fits the same template.
    if len(orbitals) == 1:
        return [("Z" * 10, -1)]
    first, second = orbitals
    out = []
    for axis in "XY":
        word = list("Z" * 10)
        word[first] = word[second] = axis
        out.append(("".join(word), 2))
    return out


def word_counts(scores):
    totals = defaultdict(int)
    for group in scores.values():
        for left, right, value in group:
            for (a, wa), (b, wb) in product(local_words(left), local_words(right)):
                totals[a + b] += value * wa * wb
    assert all(totals.values())
    placements = {tuple(i for i, z in enumerate(w) if z != "Z") for w in totals}
    assert (len(totals), len(placements)) == (2441, 628)
    return len(totals), len(placements)


def product_rank(h, cut):
    # Use the invertible site basis Z, |1><0|, |0><1| for the full-support
    # tensor. Factors omitted in the coefficient convention scale each
    # flattened row/column by a nonzero constant (see README).
    states = [
        2**20 - 1 - (1 << a) - (1 << (10 + b)) for a, b in product(range(10), repeat=2)
    ]
    table = defaultdict(int)
    for x, row in zip(states, h):
        for y, v in zip(states, row):
            if v:
                table[x & ~y, y & ~x] += v
    left, right, entries = {}, {}, {}
    for (u, d), v in table.items():
        if not v:
            continue
        a = left.setdefault((u & cut, d & cut), len(left))
        b = right.setdefault((u & ~cut, d & ~cut), len(right))
        entries[a, b] = v
    rows = [[0] * len(right) for _ in left]
    for (a, b), v in entries.items():
        rows[a][b] = v % 1000003
    return nmod_mat(rows, 1000003).rank()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    h, _ = project_source(DEFAULT_SOURCE)
    print("Pauli counts (arbitrary, spin-dephased):", word_counts(extract_scores(h)))
    mixed = product_rank(h, 0x35BE0)
    spin = product_rank(h, (1 << 10) - 1)
    assert (mixed, spin) == (162, 46)
    print("Arbitrary-axis lower bounds (arbitrary, spin-dephased):", mixed, spin)
