"""Single-shot energy variance from the Born probabilities of all 2^20 outcomes."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["OMP_NUM_THREADS"] = "2"

import argparse
import json
import sys
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np
from scipy.linalg import solve

HERE = Path(__file__).resolve().parent


def molecule(source, auditor):
    sys.path.insert(0, str(auditor))
    from verify_four import restrict

    matrix, scale = restrict(source)
    return np.array([[v / scale for v in row] for row in matrix])


def local_outcomes(n, degrees):
    # Rows are readouts; columns label the one unoccupied orbital in this block.
    bits = (np.arange(1 << n)[:, None] >> np.arange(n)) & 1
    theta = np.deg2rad(degrees)
    c, s = np.cos(theta / 2), np.sin(theta / 2)
    basis = np.array([[c, s], [-s, c]])
    physical = np.ones((n, n), int) - np.eye(n, dtype=int)
    projections = np.prod(basis[bits[:, None, :], physical[None, :, :]], axis=2)
    return 1 - 2 * bits, projections


def local_scores(n, degrees, reference=None):
    outcomes, amplitudes = local_outcomes(n, degrees)
    i, j = np.array(list(combinations_with_replacement(range(n), 2))).T
    columns = amplitudes[:, i] * amplitudes[:, j]
    c, s = np.cos(np.deg2rad(degrees)), np.sin(np.deg2rad(degrees))
    if degrees in (0, 90):
        scores = (
            (outcomes[:, i] + 1) / 2
            if degrees == 0
            else outcomes[:, i] * outcomes[:, j]
        )
        scores[:, i != j if degrees == 0 else i == j] = 0
        target = np.diag(i == j if degrees == 0 else i != j)
    elif reference is None:
        scores = (outcomes[:, i] + c) * (outcomes[:, j] + c) / s**2
        scores[:, i == j] = (outcomes + c) / (2 * c)
        target = np.eye(len(i))
    else:
        # Minimum second moment for the chosen full-support reference distribution.
        weights = (amplitudes**2) @ reference
        weighted = columns / weights[:, None]
        scores = solve(columns.T @ weighted, weighted.T, assume_a="pos").T
        target = np.eye(len(i))
    residual = np.max(np.abs(columns.T @ scores - target))
    assert residual < 2e-8, residual
    return amplitudes, scores


def moments(state, a, b, score):
    output = a @ state @ b.T
    probability = output**2
    assert abs(probability.sum() - 1) < 1e-10
    mean = np.sum(probability * score)
    variance = np.sum(probability * (score - mean) ** 2)
    return float(mean), float(variance)


def calculate(H):
    n = int(round(np.sqrt(len(H))))
    i, j = np.array(list(combinations_with_replacement(range(n), 2))).T
    # These two holes were fixed using diagonal energies alone. The spin-swapped
    # determinant is degenerate to binary64 precision in the archived input.
    i_ref, j_ref = 6, 9
    determinant = np.zeros((n, n))
    determinant[i_ref, j_ref] = 1.0
    # Carry a constant analytically. This choice also fixes the simple parity
    # estimator outside the promise, where many unbiased scoring rules exist.
    offset = H.diagonal()[n * i_ref + j_ref]
    centered = H - np.eye(n * n) * offset
    coeff = centered[(n * i[:, None] + i[None, :]), (n * j[:, None] + j[None, :])]
    eigenvalues, eigenvectors = np.linalg.eigh(H)
    ground = eigenvectors[:, 0].reshape(n, n)
    assert np.max(abs(H @ ground.ravel() - eigenvalues[0] * ground.ravel())) < 1e-9
    results = dict(
        ground=float(eigenvalues[0]),
        determinant_energy=float(offset),
        reference_holes=[int(i_ref), int(j_ref)],
        squared_overlap=float(ground[i_ref, j_ref] ** 2),
    )
    states = [determinant, ground]
    expected = np.array([offset, eigenvalues[0]])

    def single(degrees, population):
        a, f = local_scores(n, degrees, population[0])
        b, g = local_scores(n, degrees, population[1])
        score = f @ coeff @ g.T
        m, v = np.array([moments(t, a, b, score) for t in states]).T
        assert max(abs(m + offset - expected)) < 1e-7
        return v.tolist()

    reference = np.array([determinant.sum(axis=1), determinant.sum(axis=0)])
    reference = 0.95 * reference + 0.05 / n
    results["tilt_3_4_5_simple"] = single(np.rad2deg(np.arctan2(4, 3)), [None, None])
    results["tilt_3_4_5_dual"] = single(np.rad2deg(np.arctan2(4, 3)), reference)
    # Pick the angle using only the reference determinant. Ground-state energy
    # and population are excluded from parameter selection.
    candidates = [(degrees, single(degrees, reference)) for degrees in range(10, 81, 5)]
    angle, values = min(candidates, key=lambda v: v[1][0])
    results["selected_angle_degrees"] = angle
    results["selected_variances"] = values
    results["angle_sweep"] = candidates
    group_vars, group_means = [], []
    for x, y in [(0, 0), (0, 90), (90, 0), (90, 90)]:
        a, f = local_scores(n, x)
        b, g = local_scores(n, y)
        m, v = np.array([moments(t, a, b, f @ coeff @ g.T) for t in states]).T
        group_vars.append(v.tolist())
        group_means.append(m)
    assert max(abs(np.sum(group_means, axis=0) + offset - expected)) < 1e-8
    results["pauli_group_variances"] = group_vars
    results["pauli_oracle_allocation"] = (np.sqrt(group_vars).sum(axis=0) ** 2).tolist()
    results["pauli_equal_allocation"] = (4 * np.sum(group_vars, axis=0)).tolist()
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--auditor", type=Path, default=HERE / "independent")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = calculate(molecule(args.source, args.auditor))
    report = json.dumps(result, indent=2)
    print(report)
    if args.output:
        args.output.write_text(report + "\n", encoding="utf-8")
