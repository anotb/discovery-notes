# /// script
# requires-python = "==3.12.*"
# dependencies = [
#   "invrs-gym==1.6.2", "fmmax==1.7.1", "imageruler==0.3.0",
#   "jax==0.12.1", "jaxlib==0.12.1", "totypes==0.9.1", "numpy==2.5.5",
#   "scipy==1.18.1", "refractiveindex2==0.1.1", "threadpoolctl==3.8.0",
# ]
# ///
"""Rescore both designs on the three selection panels using the parent packet's evaluator."""
import argparse
import dataclasses
import json
from pathlib import Path
import sys
from unittest.mock import patch

import jax
import jax.numpy as jnp
import numpy as np
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import verify as core

PANELS = {
    'nominal': core.BANDS,
    'midpoints': core.MIDPOINTS,
    'outer': (.425, .475, .525, .575, .625, .675),
}
HASH = '6a602ca494600133ded10b4dfd961977fca6541fdf7a5daae86d8782ac08933d'


def load():
    parent, parent_checks = core.read_design('parent')
    with patch.object(core, 'HERE', HERE), patch.dict(core.SHA256, {'candidate': HASH}):
        candidate, candidate_checks = core.read_design('candidate')
    expected = np.roll(parent['density_metasurface'].array, (6, 6), axis=(0, 1))
    if not np.array_equal(candidate['density_metasurface'].array, expected):
        raise ValueError('Unexpected mask transformation')
    if candidate_checks['thickness_um'] != parent_checks['thickness_um'] or candidate_checks['spacer_um'] != 2.2515:
        raise ValueError('Unexpected layer dimensions')
    return {'parent': parent, 'candidate': candidate}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--panel', choices=list(PANELS), help='Run one panel. Default runs all three.')
    parser.add_argument('--geometry-only', action='store_true')
    parser.add_argument('--terms', type=int, default=1000)
    args = parser.parse_args()
    jax.config.update('jax_enable_x64', True)
    jax.config.update('jax_platform_name', 'cpu')
    designs = load()
    if args.geometry_only:
        print('Hashes, geometry, symmetry and 100 nm feature constraints verified.')
        return
    sim = dataclasses.replace(core.bayer.BAYER_SIM_PARAMS, approximate_num_terms=args.terms)
    challenge = core.bayer.bayer_sorter(sim_params=sim)

    @jax.jit
    def transmit(params, wavelength):
        return challenge.component.response(params, wavelength=wavelength)[0].transmission

    scores = {}
    panels = [args.panel] if args.panel else PANELS
    with threadpool_limits(limits=3):
        for label, params in designs.items():
            scores[label] = {}
            for name in panels:
                waves = PANELS[name]
                t = {w: np.asarray(transmit(params, jnp.array([w])))[0] for w in waves}
                scores[label][name] = core.summarize(challenge, waves, t)
                print(label, name, scores[label][name]['worst_color'], flush=True)
    print(json.dumps(scores, indent=2))


if __name__=='__main__':
    main()
