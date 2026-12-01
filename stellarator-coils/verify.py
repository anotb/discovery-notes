import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from coilphysics import (basis, coefficients, curvature, expand, field, segment_field,
                         surface_grid, transforms)


def check(case, coilset, ntheta, nphi, nq, polygon=False, shift=0.5):
    coeff = coefficients(coilset)
    order = coeff.shape[1] // 2
    t = 2 * np.pi * np.arange(nq) / nq
    x = basis(order, t) @ coeff
    v = basis(order, t, 1) @ coeff
    a = basis(order, t, 2) @ coeff
    matrices, signs = transforms(coilset['n_field_periods'])
    amps = np.kron(signs, coilset['currents'])
    xf = expand(x, matrices)
    surface, normal, area = surface_grid(case['boundary'], ntheta, nphi, shift=shift)
    if polygon:
        b = segment_field(surface, xf, amps)
    else:
        b = field(surface, xf, expand(v, matrices), amps * (2 * np.pi / nq * 1e-7))
    bmag = np.linalg.norm(b, axis=1)
    normalized_field = np.einsum('ij,ij->i', b, normal) / bmag
    half = len(x)
    min_cc = min(float(np.min(cKDTree(xf[j]).query(x[i])[0]))
                 for i in range(half) for j in range(i+1, len(xf)))
    # surface_grid(half=False) spans one field period. Rotate at fixed resolution.
    surface_period, _, _ = surface_grid(case['boundary'], ntheta, 2 * nphi, half=False)
    surface_full = expand(surface_period[None], matrices[::2]).reshape(-1, 3)
    min_cp = float(np.min(cKDTree(surface_full).query(x.reshape(-1, 3))[0]))
    return {
        'fourier_order': order,
        'mean_abs_normalized_field': float(np.mean(np.abs(normalized_field))),
        'area_weighted_rms_normalized_field': float(np.sqrt(np.average(normalized_field**2, weights=area))),
        'max_abs_normalized_field': float(np.max(np.abs(normalized_field))),
        'min_coil_coil_sampled_m': min_cc,
        'min_coil_plasma_sampled_m': min_cp,
        'max_curvature_sampled_per_m': float(np.max(curvature(v, a))),
        'total_length_m': float(np.sum(np.mean(np.linalg.norm(v, axis=-1), axis=1)) *
                                (2 * np.pi) * len(matrices)),
        'mean_boundary_field_t': float(np.average(bmag, weights=area))
    }


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('candidate', nargs='?', type=Path)
    parser.add_argument('--theta', type=int, default=160)
    parser.add_argument('--phi', type=int, default=96)
    parser.add_argument('--coil', type=int, default=320)
    parser.add_argument('--polygon', action='store_true')
    parser.add_argument('--shift', type=float, default=0.5)
    args = parser.parse_args()
    case = json.loads(Path(__file__).with_name('case.json').read_text())
    design = case['reference'] if args.candidate is None else json.loads(args.candidate.read_text())
    print(json.dumps(check(case, design, args.theta, args.phi, args.coil, args.polygon, args.shift), indent=2))
