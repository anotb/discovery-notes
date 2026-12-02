"""Generate four exact HCl energy scores and the three-setting indistinguishability bound."""

import argparse
from decimal import Decimal
from fractions import Fraction
import hashlib
from itertools import combinations, product
import json
from pathlib import Path

N = 10
DIGEST = "4838fec26d461f8fb082d4b031480f6ac65c84d75c88799cb8b46061cfb26b2c"
DEFAULT_SOURCE = Path(__file__).resolve().parent.parent / "larger/inputs/HClJW.txt"


def project_source(source):
    raw = source.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == DIGEST
    fields = raw.decode("ascii").split()
    words, coefficients = fields[::2], list(map(Decimal, fields[1::2]))
    assert len(words) == len(coefficients) == 4427
    denominator = 10 ** max(-v.as_tuple().exponent for v in coefficients)
    full = (1 << (2 * N)) - 1
    states = [
        full ^ (1 << i) ^ (1 << (N + j)) for i, j in product(range(N), repeat=2)
    ]
    index = {state: n for n, state in enumerate(states)}
    matrix = [[0] * len(states) for _ in states]
    for word, coefficient in zip(words, coefficients):
        assert len(word) == 2 * N and set(word) <= set("IXYZ")
        flips = sum(1 << i for i, axis in enumerate(word) if axis in "XY")
        phases = sum(1 << i for i, axis in enumerate(word) if axis in "YZ")
        count_y = word.count("Y")
        assert count_y % 2 == 0
        units = Fraction(coefficient) * denominator
        assert units.denominator == 1
        signed = int(units) * (-1) ** (count_y // 2)
        for col, state in enumerate(states):
            row = index.get(state ^ flips)
            if row is not None:
                matrix[row][col] += signed * (-1) ** (state & phases).bit_count()
    return matrix, denominator


def extract_scores(matrix):
    # A singleton descriptor [i] projects onto hole i (read Z).
    # A pair descriptor [i,k] exchanges holes i and k (read the X_i X_k parity).
    labels = [(i,) for i in range(N)] + list(combinations(range(N), 2))
    scores = {bases: [] for bases in ("ZZ", "ZX", "XZ", "XX")}
    rebuilt = [[0] * (N * N) for _ in range(N * N)]
    for up, down in product(labels, repeat=2):
        coefficient = matrix[N * up[0] + down[0]][N * up[-1] + down[-1]]
        if not coefficient:
            continue
        axes = ("Z" if len(up) == 1 else "X") + ("Z" if len(down) == 1 else "X")
        scores[axes].append([up, down, coefficient])
        for (a, b), (c, d) in product(
            {(up[0], up[-1]), (up[-1], up[0])},
            {(down[0], down[-1]), (down[-1], down[0])},
        ):
            rebuilt[N * a + c][N * b + d] += coefficient
    assert rebuilt == matrix
    return scores


def outcome_score(axes, up_outcomes, down_outcomes, scores, denominator):
    """Score one shot. Angles are chosen by spin block, outcomes in orbital order."""
    assert axes in scores
    for block in (up_outcomes, down_outcomes):
        assert len(block) == N and all(value in (-1, 1) for value in block)

    def factor(label, outcomes):
        if len(label) == 1:
            return (1 + outcomes[label[0]]) // 2
        i, k = label
        return outcomes[i] * outcomes[k]

    numerator = sum(
        c * factor(up, up_outcomes) * factor(down, down_outcomes)
        for up, down, c in scores[axes]
    )
    return Fraction(numerator, denominator)


def logical_witness(matrix, denominator):
    # Hole indices 0,1 in each spin block give logical basis 00, 01, 10, 11.
    indices = [0, 1, N, N + 1]
    values = [[matrix[i][j] for j in indices] for i in indices]
    coeffs = {}
    for left, right in product("XZ", repeat=2):
        trace = 0
        for i, j in product(range(2), repeat=2):
            k = i ^ (left == "X")
            l = j ^ (right == "X")
            sign = (-1) ** (i * (left == "Z") + j * (right == "Z"))
            trace += sign * values[2 * i + j][2 * k + l]
        coeffs[left + right] = Fraction(trace, 4 * denominator)
    assert min(map(abs, coeffs.values())) == Fraction("0.023124016545187028")
    return coeffs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", nargs="?", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--write-scores", type=Path)
    args = parser.parse_args()
    matrix, denominator = project_source(args.source)
    scores = extract_scores(matrix)
    coeffs = logical_witness(matrix, denominator)
    if args.write_scores:
        args.write_scores.write_text(json.dumps(dict(
            source_sha256=DIGEST, denominator=denominator, settings=scores,
            logical_coefficients={key: str(value) for key, value in coeffs.items()},
        ), indent=2) + "\n", encoding="utf-8")
    print("All 10,000 energy matrix entries agree exactly.")
    print("Nonzero scores:", {key: len(rows) for key, rows in scores.items()})
    print("Logical witness (hartree):", {key: str(value) for key, value in coeffs.items()})
    print("Three-setting worst-case error >= 23.124016545187028 millihartree.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without -O.")
    main()
