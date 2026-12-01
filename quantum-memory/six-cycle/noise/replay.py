"""Recompute the six-cycle physical silent-error coefficients for both schedules."""
import argparse
from collections import Counter, defaultdict
from functools import reduce
import hashlib
import json
from operator import or_
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
import stim

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parent.parent)]
import verify as six
from fault_sites import fault_sites


def stim_rates(circuit, p):
    scaled = stim.Circuit()
    for op in circuit.flattened():
        if op.name in {'X_ERROR', 'Z_ERROR', 'DEPOLARIZE1', 'DEPOLARIZE2'}:
            scaled.append(op.name, op.targets_copy(), p)
        else:
            scaled.append(op)
    rates = Counter()
    for mechanism in scaled.detector_error_model(flatten_loops=True).flattened():
        if mechanism.type != 'error':
            continue
        label = 0
        for target in mechanism.targets_copy():
            if target.is_relative_detector_id():
                label ^= 1 << target.val
            elif target.is_logical_observable_id():
                label ^= 1 << (circuit.num_detectors + target.val)
        if label:
            rates[label] += 15 * mechanism.args_copy()[0] / p
    return rates


def convolve(factors, prune):
    """Multiply weighted XOR distributions, optionally closing exposed detectors early."""
    possible = [reduce(or_, factor, 0) for factor in factors]
    masses = {0: 1}
    for i, factor in enumerate(factors):
        remaining = reduce(or_, possible[i+1:], 0)
        next_masses = defaultdict(int)
        for h, count in masses.items():
            for residual, weight in factor.items():
                syndrome = h ^ residual
                if not prune or syndrome & ~remaining == 0:
                    next_masses[syndrome] += count * weight
        masses = next_masses
    return masses


def physical_weight(factors):
    masks = [reduce(or_, f, 0) for f in factors]
    reduced = []
    for i, factor in enumerate(factors):
        elsewhere = reduce(or_, masks[:i] + masks[i+1:], 0)
        reduced.append({h: w for h, w in factor.items() if h & ~elsewhere == 0})
    sequential = convolve(reduced, True).get(0, 0)
    reduced.sort(key=len, reverse=True)
    left = convolve(reduced[::2], False)
    right = convolve(reduced[1::2], False)
    assert sequential == sum(weight * right.get(h, 0) for h, weight in left.items())
    return sequential


def calculate(cfg, basis, saved, bb, problem, work):
    with patch.object(bb, 'supports', return_value=six.gate_supports(cfg, bb)):
        circuit = bb.build('bb90', basis, 6)
    weights, sites, site_counts, alternatives = fault_sites(circuit)
    assert (sum(site_counts.values()), alternatives, circuit.num_detectors) == (6660, 56340, 540)
    for p in (1e-7, 1e-8):
        rates = stim_rates(circuit, p)
        assert rates.keys() == weights.keys()
        assert max(abs(v - weights[h]) for h, v in rates.items()) < 0.001
    coords = circuit.get_detector_coordinates()
    rows = [r for r in sorted(coords) if (coords[r][3] >= 3) == (basis == 'Z')]
    assert len(rows) == 315
    mem = sum(1 << r for r in rows)
    compact = {1 << r: 1 << i for i, r in enumerate(rows)}
    detector_mask = (1 << circuit.num_detectors) - 1
    grouped = defaultdict(Counter)
    site_masks = defaultdict(int)
    for label, weight in weights.items():
        detector = label & detector_mask
        tmp, retained = detector & mem, 0
        while tmp:
            bit = tmp & -tmp
            tmp ^= bit
            retained |= compact[bit]
        signature = retained, label >> circuit.num_detectors
        grouped[signature][detector & ~mem] += weight
        site_masks[signature] |= sum(1 << site for site in sites[label])
    sector = six.sector(cfg, basis, bb, problem, work / 'circuit.stim')
    cols = sorted(zip(sector.h, sector.l))
    assert len(cols) == 2790
    tuples = [tuple(map(int, row)) for row in saved]
    assert len(tuples) == len(set(tuples))
    numerator = 0
    for support in tuples:
        assert len(set(support)) == len(support) == 9 and tuple(sorted(support)) == support
        assert 0 <= support[0] and support[-1] < len(cols)
        signatures = [cols[i] for i in support]
        detector = logical = occupied = 0
        for sign in signatures:
            detector ^= sign[0]
            logical ^= sign[1]
            assert occupied & site_masks[sign] == 0
            occupied |= site_masks[sign]
        assert detector == 0 and logical != 0
        numerator += physical_weight([grouped[sign] for sign in signatures])
    return numerator, len(weights)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('tropidist', type=Path)
    ap.add_argument('--recount', action='store_true', help='Also reprove completeness of the stored supports')
    args = ap.parse_args()
    checkout = args.tropidist.resolve()
    revision = subprocess.check_output(['git', '-C', str(checkout), 'rev-parse', 'HEAD'], text=True).strip()
    assert revision == six.UPSTREAM
    sys.path[:0] = [str(checkout), str(checkout / 'papers')]
    import bb6_depth7 as bb
    from cdist import problem

    cert = json.loads((HERE / 'certificate.json').read_text())
    archive = HERE / 'supports.npz'
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == cert['supports_sha256']
    target = (HERE.parent / 'schedule.json').read_bytes()
    assert hashlib.sha256(target).hexdigest() == cert['schedule_sha256']
    baseline = dict(instance='bb90-d7', sx=[[1,3,5,6,0,2]]*45, sz=[[0,6,4,3,5,1]]*45)
    totals = {}
    with TemporaryDirectory() as tmp, np.load(archive) as cache:
        work = Path(tmp)
        for name, cfg in [('baseline', baseline), ('candidate', json.loads(target))]:
            total = 0
            expected = cert['basis_results'][name]
            if args.recount:
                path = work / (name + '.json')
                path.write_text(json.dumps(cfg))
                cmd = [sys.executable, str(HERE.parent / 'verify.py'), str(checkout), '--schedule', str(path)]
                counts = json.loads(subprocess.check_output(cmd, text=True))['sectors']
                assert all(counts[b]['weight9'] == expected[b]['minimum_sets'] for b in 'XZ')
            for basis in 'XZ':
                rows = cache[f'{name}_{basis}']
                info = expected[basis]
                assert rows.shape == (info['minimum_sets'], 9)
                assert hashlib.sha256(rows.tobytes()).hexdigest() == info['sha256_support_rows']
                numerator, ncols = calculate(cfg, basis, rows, bb, problem, work)
                assert numerator == info['numerator'] and ncols == info['full_signatures']
                print(f'{name} {basis}: {numerator} / {15**9} = {numerator / 15**9:.6f}', flush=True)
                total += numerator
            totals[name] = total
    reduction = 100 * (1 - totals['candidate'] / totals['baseline'])
    print(f'Equal-basis average reduction: {reduction:.8f}%')


if __name__ == '__main__':
    main()
