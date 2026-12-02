"""Exact sample error floors for decision tables using absolute decoder bits.

Each circuit condition gets its own lookup table. A table cell's optimal
answer in hindsight is the observed majority logical bit. No symmetry or
learning restrictions are imposed.
"""
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parent


def minimum_errors(code, truth, number_of_patterns):
    zeros = np.bincount(code[truth == 0], minlength=number_of_patterns)
    ones = np.bincount(code[truth == 1], minlength=number_of_patterns)
    return int(np.minimum(zeros, ones).sum())


def main():
    # Columns consider each neural decoder separately, then both jointly.
    totals = np.zeros((2, 3), dtype=np.int64)
    wrapper = np.zeros((2, 2), dtype=np.int64)
    with np.load(ROOT / "decisions.npz") as decisions, np.load(ROOT / "hard-votes.npz") as four:
        assert set(decisions.files) == set(four.files) and len(four.files) == 90
        for run in decisions.files:
            record = decisions[run]
            truth = record & 1
            even_odd = (record >> 1) & 1
            prior_acquisitions = (record >> 3) & 1
            votes = four[run]
            assert votes.shape == truth.shape == (50_000,) and votes.max() < 16
            errors = [
                minimum_errors(votes + 16*even_odd, truth, 32),
                minimum_errors(votes + 16*prior_acquisitions, truth, 32),
                minimum_errors(votes + 16*even_odd + 32*prior_acquisitions, truth, 64),
            ]
            changed = [int(np.count_nonzero(((record >> shift) & 1) != truth)) for shift in (2, 4)]
            totals[0] += errors
            wrapper[0] += changed
            if run.rsplit("/", 1)[1] not in {"r03", "r20"}:
                totals[1] += errors
                wrapper[1] += changed
    assert totals.tolist() == [[924935, 918819, 912264], [831466, 827527, 821653]]
    assert wrapper.tolist() == [[937362, 933276], [828787, 826841]]
    print("Input set: four conventional calls plus even/odd neural, causal neural, or both.")
    for label, floor, observed in zip(("All shots", "Paper durations"), totals, wrapper):
        print(label, "hard-bit floors", floor.tolist(), "frozen wrapper errors", observed.tolist())


if __name__ == "__main__":
    main()
