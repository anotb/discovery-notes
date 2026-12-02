"""Independent tilted-crown positivity checks and variational population bounds."""

import argparse
import json
import os
import sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path

os.environ['OPENBLAS_NUM_THREADS'] = '4'
os.environ['OMP_NUM_THREADS'] = '4'

import numpy as np

HERE = Path(__file__).resolve().parent
POPULATIONS = HERE.parent
PYROCHLORE = POPULATIONS.parent
sys.path.insert(0, str(PYROCHLORE / 'independent'))
from geometry_check import cover, exact_nulls, swap
from independent_proof import prove
from spectrum import compressed, local_hamiltonian, make_block, symmetry

sys.path.insert(0, str(PYROCHLORE / 'entanglement-depth/upper'))
from verify import build, trial_energy


def projectors(sites, n):
    """Return twelve times the tetrahedron's three spin projectors on n spins."""
    ident = np.eye(2**n, dtype=np.int64)
    # For four spin-halves S_tot^2 is exactly the sum of the six transpositions.
    casimir = sum(swap(i, j, n) for i, j in combinations(sites, 2))
    numer = [3 * casimir @ (6 * ident - casimir), casimir @ (casimir - 2 * ident)]
    assert all(not np.any(m % 2) for m in numer)
    p1, p2 = [m // 2 for m in numer]
    packed = [12 * ident - p1 - p2, p1, p2]
    for spin, rank, projector in zip(range(3), (2, 9, 5), packed):
        assert np.array_equal(projector, projector.T)
        assert np.array_equal(projector @ projector, 12 * projector)
        assert np.array_equal(casimir @ projector, spin * (spin + 1) * projector)
        assert projector.trace() == 12 * rank * 2**(n - 4)
    return packed


def verify(case, project, trial):
    # Read only the proposed coefficients and bound. Reconstruct all operators.
    data = json.loads((POPULATIONS / (case + '.json')).read_bytes())
    spin, sign, d, s = [data[k] for k in ('spin', 'sign', 'scale', 'snum')]
    assert (spin, sign) == {'triplet_lower': (1, 1), 'quintet_upper': (2, -1)}[case]
    assert len(data['wnum']) == 28 and s > 0 and d == 2**20
    u = F(*data['energy_upper'])
    assert -12 * u - 2 > 0 and (-12 * u - 2)**2 < 13
    assert trial < u
    slope = F(s, d)
    original = F(*data['population_bound'])
    b = slope * u + sign * original / 2
    rounded_trial_bound = sign * 2 * (b - slope * F('-0.47121610'))
    sharpened = sign * 2 * (b - slope * trial)

    # The last physical coefficient removes (d - s)/d of the exchange. The
    # existing 28 repartitioning terms retain their supplied coefficients.
    h, unit = local_hamiltonian(data['wnum'] + [d - s], d)
    # project[spin] = 12(P_left + P_right). Each tetrahedron is counted twice
    # in the crown's six local stencils and twelve times by the crown covering.
    # Its coefficient here is sign/24. Scale the tilted operator by 9/16 to
    # eliminate the odd factor in 24*12, then double numerator and denominator
    # so the binary denominator also exactly represents the target shift.
    assert unit % 32 == 0
    h = 2 * (9 * h + sign * (unit // 32) * project[spin])
    unit *= 32
    target = F(9, 16) * b
    assert (unit * target).denominator == 1
    reduced = {(a, c): compressed(h, a, c) for a, c in product(range(2), repeat=2)}
    groups = Counter(symmetry(f) for f in product(range(2), repeat=6))
    assert len(groups) == 13
    records, nstates = [], 0
    for flag, mult in sorted(groups.items()):
        _, weights, K = make_block(flag, reduced)
        rec = prove(K, weights, unit, target)
        nstates += mult * len(weights)
        rec['sector'] = ''.join(map(str, flag))
        records.append(rec)
        print(case, rec['sector'], rec['size'], rec['margin_units'], flush=True)
    assert nstates == comb(18, 9)
    return {
        'spin': spin,
        'sign': sign,
        'original': str(original),
        'crown_lower': str(b),
        'slope': str(slope),
        'rounded_trial_bound': str(rounded_trial_bound),
        'sharpened': str(sharpened),
        'zero_magnetization_states': nstates,
        'sectors': records,
    }


def main():
    if not __debug__:
        raise RuntimeError('Python assertion checks must be enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='Save the positivity receipts and exact bounds.')
    args = parser.parse_args()
    bare = projectors(range(4), 4)
    # Independent calibration on the singlet-product and polarized controls.
    singlet = np.kron([0, 1, -1, 0], [0, 1, -1, 0])
    assert np.array_equal(bare[0] @ singlet, 12 * singlet)
    assert bare[2][0, 0] == 12
    left = projectors((0, 1, 3, 4), 7)
    right = projectors((0, 2, 5, 6), 7)
    project = [a + b for a, b in zip(left, right)]
    counts = [cover(i) for i in (4, 5)]
    exact_nulls()
    trial = sum(trial_energy(edges, 64) for edges in build()) / 48
    assert trial < F('-0.47121610')
    results = [verify(case, project, trial) for case in ('triplet_lower', 'quintet_upper')]
    # Round to six decimal places in percent toward the weaker bound.
    for row in results:
        prob = F(row['sharpened'])
        sign = row['sign']
        scaled = sign * prob * 10**8
        digits = sign * (scaled.numerator // scaled.denominator)
        symbol = '>=' if sign == 1 else '<='
        print(f"p{row['spin']} {symbol} {digits // 10**6}.{digits % 10**6:06d}%")
    if args.output:
        receipt = {'cover': counts, 'energy_upper': str(trial), 'checks': results}
        args.output.write_text(json.dumps(receipt, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
