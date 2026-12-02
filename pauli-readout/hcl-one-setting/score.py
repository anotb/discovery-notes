"""Score one or more 20-bit tilted-axis HCl readouts, in the source's orbital order."""

import argparse
from fractions import Fraction

from four_pauli import DEFAULT_SOURCE, N, extract_scores, project_source


def scores_for_block(bits):
    # Both scores below are integers when multiplied by 48.
    t = [8 if b == "0" else -2 for b in bits]  # 5u+3, where u is +1 or -1
    scores = {(i,): 8 * v for i, v in enumerate(t)}
    scores.update({(i, j): 3 * t[i] * t[j] for i in range(N) for j in range(i + 1, N)})
    return scores


def score(bits, coefficients, denominator):
    if len(bits) != 2 * N or set(bits) - {"0", "1"}:
        raise ValueError(
            "Expected 20 readout bits in source order, with 0 for +1 and 1 for -1"
        )
    up = scores_for_block(bits[:N])
    down = scores_for_block(bits[N:])
    total = sum(weight * up[i] * down[j] for i, j, weight in coefficients)
    return Fraction(total, 48**2 * denominator)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("readouts", nargs="+")
    args = parser.parse_args()
    matrix, scale = project_source(DEFAULT_SOURCE)
    constant = matrix[69][69]  # energy of the reference determinant with holes (6, 9)
    for row in range(len(matrix)):
        matrix[row][row] -= constant
    terms = [term for group in extract_scores(matrix).values() for term in group]
    mean = Fraction(constant, scale) + sum(score(bits, terms, scale) for bits in args.readouts) / len(args.readouts)
    print(f"Mean score over {len(args.readouts)} readouts: {float(mean):.10f} hartree")
