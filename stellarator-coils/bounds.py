"""Quantify discretization error in distances and curvature using Fourier derivative bounds."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from coilphysics import basis, coefficients, curvature, expand, surface_grid, transforms


def derivative_bound(coeff, derivative):
    order = coeff.shape[1] // 2
    sine = coeff[:, :order, :][:, ::-1]
    cosine = coeff[:, order+1:, :]
    harmonic_upper = np.sqrt(np.sum(sine**2 + cosine**2, axis=-1))
    return harmonic_upper @ np.arange(1, order+1)**derivative


def evaluate(case, coilset, nq=16384, ns=480, np_=640):
    coeff = coefficients(coilset)
    order = coeff.shape[1] // 2
    half_step = np.pi / nq
    t = np.arange(nq) * 2 * half_step
    x, v, a, jerk = (basis(order, t, d) @ coeff for d in range(4))
    matrices, _ = transforms(coilset['n_field_periods'])
    xf = expand(x, matrices)
    coil_fill = half_step * (np.max(np.linalg.norm(v, axis=-1), axis=1)
                            + half_step * derivative_bound(coeff, 2))
    k = np.max(curvature(v, a), axis=1)
    vmin = np.min(np.linalg.norm(v, axis=-1), axis=1) - half_step * derivative_bound(coeff, 2)
    amax = np.max(np.linalg.norm(a, axis=-1), axis=1) + half_step * derivative_bound(coeff, 3)
    jmax = np.max(np.linalg.norm(jerk, axis=-1), axis=1) + half_step * derivative_bound(coeff, 4)
    k_lipschitz = jmax / vmin**2 + 3 * amax**2 / vmin**3
    min_cc, min_cc_lower = np.inf, np.inf
    trees = [cKDTree(c) for c in xf]
    low, high = xf.min(axis=1), xf.max(axis=1)
    nc = len(coeff)
    for i in range(nc):
        for j in range(i+1, len(xf)):
            delta = coil_fill[i] + coil_fill[j % nc]
            box_gap = np.linalg.norm(np.maximum(np.maximum(low[i] - high[j], low[j] - high[i]), 0))
            if box_gap-delta >= min_cc:
                continue
            distance = trees[j].query(x[i])[0].min()
            min_cc = min(min_cc, distance)
            min_cc_lower = min(min_cc_lower, distance - delta)

    boundary = case['boundary']
    rc, zs = (np.asarray(boundary[key]) for key in ('r_cos', 'z_sin'))
    m, n = np.indices(rc.shape)
    nfp = coilset['n_field_periods']
    n = (n - rc.shape[1]//2) * nfp
    magnitudes = np.abs(rc) + np.abs(zs)
    theta_bound = np.sum(m * magnitudes)
    phi_bound = np.sum(np.abs(n) * magnitudes) + np.sum(np.abs(rc))
    surface_fill = theta_bound * np.pi / ns + phi_bound * np.pi / (nfp * np_)
    surface_period, _, _ = surface_grid(boundary, ns, np_, half=False)
    surface = expand(surface_period[None], matrices[::2]).reshape(-1, 3)
    surface_tree = cKDTree(surface)
    cp_by_coil = np.array([surface_tree.query(c)[0].min() for c in x])
    return {
        'coil_nodes': nq,
        'surface_nodes_per_field_period': [ns, np_],
        'min_coil_coil_lower_m': float(min_cc_lower),
        'min_coil_coil_upper_m': float(min_cc),
        'min_coil_plasma_lower_m': float(np.min(cp_by_coil - coil_fill - surface_fill)),
        'min_coil_plasma_upper_m': float(np.min(cp_by_coil)),
        'max_curvature_lower_per_m': float(np.max(k)),
        'max_curvature_upper_per_m': float(np.max(k + half_step * k_lipschitz)) if np.all(vmin > 0) else None,
        'min_speed_lower_m_per_rad': float(np.min(vmin)),
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('candidate', type=Path, nargs='?')
    parser.add_argument('--coil', type=int, default=16384)
    args = parser.parse_args()
    case = json.loads(Path(__file__).with_name('case.json').read_text())
    design = case['reference'] if args.candidate is None else json.loads(args.candidate.read_text())
    print(json.dumps(evaluate(case, design, nq=args.coil), indent=2))
