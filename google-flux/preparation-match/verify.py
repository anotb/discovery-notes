"""Recompute both reports and verify denominators against the measured link counts."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from direct_match import graph_events, group_indices

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / 'data'


def compare_json(actual, expected):
    if isinstance(expected, dict):
        assert actual.keys() == expected.keys()
        for key in expected:
            compare_json(actual[key], expected[key])
    elif isinstance(expected, list):
        for x, y in zip(actual, expected, strict=True):
            compare_json(x, y)
    elif isinstance(expected, float):
        np.testing.assert_allclose(actual, expected, atol=2e-12, rtol=1e-10)
    else:
        assert actual == expected


def denominators():
    bits, events = graph_events()
    conn = events['connected']
    groups, variable = group_indices(bits, conn)
    arms = []
    manifest = json.loads((HERE / 'manifest.json').read_bytes())
    for prep, source in zip(('initial_string', 'no_initial_string'), manifest['sources'], strict=True):
        stem = f'fig5bc_raw_bitstrings_{prep}'
        meta = json.loads((DATA / (stem+'.hist.json')).read_bytes())
        row, = [r['row'] for r in meta['conditions'] if r['lambda'] == 0.5 and r['step'] == 9]
        blockfile = HERE / source['output']
        assert hashlib.sha256(blockfile.read_bytes()).hexdigest() == source['output_sha256']
        with np.load(blockfile) as z, np.load(DATA / (stem+'.hist.npz')) as pools:
            raw, selected = pools['unfiltered'][row], pools['ancillas_zero'][row]
            assert np.array_equal(np.diff(z['row_boundaries']), np.full(30,665998))
            assert np.array_equal(z['counts'].sum(axis=0),raw)
            assert np.array_equal(z['counts'].sum(axis=1),np.full(30,665998))
        arms.append([raw,selected])
    connected_counts = [[(int(a.sum()),int(a[conn].sum())) for a in arm] for arm in arms]
    assert connected_counts == [[(19979940,4645247),(12416,2545)],[(19979940,3220358),(8263,597)]]
    report = json.loads((HERE / 'direct-match.json').read_bytes())
    for policy, field in enumerate(('raw_pooled','selected_pooled')):
        a, b = [np.bincount(groups, weights=arm[policy]).astype(np.int64) for arm in arms]
        for r in report[field]:
            eligible = (a >= r['min_per_class']) & (b >= r['min_per_class'])
            assert eligible.sum() == r['classes'] and variable[eligible].sum() == r['classes_with_variable_connectivity']
            fractions = [arm[eligible].sum()/arm.sum() for arm in (a,b)]
            np.testing.assert_allclose(fractions,[r['left_observed_support'],r['right_observed_support']])
            if policy == 1 and r['min_per_class'] == 1:
                assert (a[eligible].sum(), b[eligible].sum()) == (7986,6691)


if __name__ == '__main__':
    scripts = [
        ('direct_match.py',[DATA],'direct-match.json'),
        ('direct_uncertainty.py',[HERE/'initial_string.npz',HERE/'no_initial_string.npz'],'direct-raw-uncertainty.json'),
    ]
    with tempfile.TemporaryDirectory() as temporary:
        for script, arguments, report in scripts:
            out = Path(temporary) / report
            subprocess.run([sys.executable,'-B',HERE/script,*arguments,'--output',out],check=True)
            compare_json(json.loads(out.read_bytes()),json.loads((HERE/report).read_bytes()))
    denominators()
    print('Both reports reproduced. All raw compilation sizes, pooled event counts and support denominators agree.')
