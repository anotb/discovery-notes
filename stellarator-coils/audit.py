"""Offline check against the reference and the published geometry thresholds."""
import argparse
import json
from pathlib import Path

import numpy as np
from numba import get_num_threads, set_num_threads

from bounds import evaluate
from coilphysics import coefficients, field, segment_field, with_coefficients
from optimize import arclength_refit, truncate
from verify import check

HERE = Path(__file__).resolve().parent


def current_circle_check():
    radius, amps, n = 1., 1e6, 256
    t = 2 * np.pi * np.arange(n) / n
    x = radius * np.stack([np.cos(t), np.sin(t), np.zeros(n)], axis=-1)[None]
    v = radius * np.stack([-np.sin(t), np.cos(t), np.zeros(n)], axis=-1)[None]
    z = np.array([0., 0.2, 1.1])
    points = np.column_stack([np.zeros_like(z), np.zeros_like(z), z])
    continuum = 2 * np.pi * 1e-7 * amps * radius**2 / (radius**2 + z**2)**1.5
    b_fourier = field(points, x, v, np.array([amps * 1e-7 * 2 * np.pi / n]))
    b_polygon = segment_field(points, x, np.array([amps]))
    np.testing.assert_allclose(b_fourier[:, 2], continuum, rtol=1e-12)
    np.testing.assert_allclose(b_fourier[:, :2], 0., atol=1e-13)
    np.testing.assert_allclose(b_polygon[:, 2], continuum, rtol=1e-4)
    np.testing.assert_allclose(b_polygon[:, :2], 0., atol=1e-13)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('candidate', type=Path, nargs='?', default=HERE / 'candidate.json')
    parser.add_argument('--json', type=Path, help='also save the metrics to this file')
    args = parser.parse_args()
    set_num_threads(min(4, get_num_threads()))
    case = json.loads((HERE / 'case.json').read_text())
    original = case['reference']
    candidate = json.loads(args.candidate.read_text())
    orig_coeff = coefficients(original)
    new_coeff = coefficients(candidate)
    assert orig_coeff.shape == (5, 15, 3) and new_coeff.shape == (5, 11, 3)
    assert all(c['n_field_periods'] == 3 and c['is_stellarator_symmetric']
               for c in (original, candidate))
    assert original['currents'] == candidate['currents'] and len(candidate['currents']) == 5
    current_circle_check()

    baseline = check(case, original, 260, 180, 400)
    candidate_eval = check(case, candidate, 260, 180, 400)
    reference_polygon = check(case, original, 180, 128, 1024, polygon=True, shift=0.2718)
    candidate_polygon = check(case, candidate, 180, 128, 1024, polygon=True, shift=0.2718)
    reference_geometry = evaluate(case, original)
    candidate_geometry = evaluate(case, candidate)
    trunc = with_coefficients(original, truncate(orig_coeff, 5))
    arc = with_coefficients(original, arclength_refit(orig_coeff, 5))
    controls = {'direct_truncation': check(case, trunc, 150, 96, 320),
                'arclength_refit': check(case, arc, 150, 96, 320)}
    published = case['published_metrics']
    peak = 'max_abs_normalized_field'
    rms = 'area_weighted_rms_normalized_field'
    assert abs(baseline[peak] - published['desc_metrics/normalized_field_error/max']) < 1e-4
    for normal, polygon in ((baseline, reference_polygon), (candidate_eval, candidate_polygon)):
        assert abs(normal[peak] - polygon[peak]) < 5e-5
        assert abs(normal[rms] - polygon[rms]) < 1e-5
    assert max(candidate_eval[peak], candidate_polygon[peak]) < min(
        baseline[peak], reference_polygon[peak], published['desc_metrics/normalized_field_error/max'])
    assert candidate_eval[rms] < baseline[rms]
    assert candidate_eval['total_length_m'] < baseline['total_length_m']
    assert candidate_geometry['min_coil_coil_lower_m'] > max(
        reference_geometry['min_coil_coil_upper_m'], published['desc_metrics/coil_to_coil_min_distances/min'])
    assert candidate_geometry['min_coil_plasma_lower_m'] > max(
        reference_geometry['min_coil_plasma_upper_m'], published['desc_metrics/coil_to_plasma_min_distances/min'])
    assert candidate_geometry['max_curvature_upper_per_m'] < min(
        reference_geometry['max_curvature_lower_per_m'], published['desc_metrics/coil_curvatures/max'])
    results = {
        'boundary_id': case['boundary_id'], 'reference_coilset_id': case['coilset_id'],
        'physical_coils': 30, 'unique_coils': 5, 'currents_A': original['currents'],
        'fourier_field_mesh': {'theta': 260, 'phi_per_half_period': 180, 'coil_nodes': 400, 'shift': 0.5},
        'polygon_field_mesh': {'theta': 180, 'phi_per_half_period': 128, 'coil_nodes': 1024, 'shift': 0.2718},
        'reference': {'fourier': baseline, 'polygon': reference_polygon, 'geometry': reference_geometry},
        'candidate': {'fourier': candidate_eval, 'polygon': candidate_polygon, 'geometry': candidate_geometry},
        'unoptimized_order_5_controls': controls,
        'assertions_passed': True,
    }
    output = json.dumps(results, indent=2) + '\n'
    if args.json:
        args.json.write_text(output)
    print(output, end='')


if __name__ == '__main__':
    main()
