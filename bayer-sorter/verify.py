# /// script
# requires-python = "==3.12.*"
# dependencies = [
#   "invrs-gym==1.6.2", "fmmax==1.7.1", "imageruler==0.3.0",
#   "jax==0.12.1", "jaxlib==0.12.1", "totypes==0.9.1", "numpy==2.5.5",
#   "scipy==1.18.1", "refractiveindex2==0.1.1", "threadpoolctl==3.8.0",
# ]
# ///
"""Run the INVRS Maxwell solver on the two supplied parameter files."""

import argparse
import dataclasses
import hashlib
import json
from pathlib import Path

import imageruler
import jax
import jax.numpy as jnp
import numpy as np
from threadpoolctl import threadpool_limits
from totypes import json_utils
from invrs_gym.challenges.bayer import challenge as bayer
from invrs_gym.challenges.bayer.component import BayerResponse


HERE = Path(__file__).resolve().parent
BANDS = (0.433, 0.467, 0.533, 0.567, 0.633, 0.667)
MIDPOINTS = (0.45, 0.55, 0.65)
SHA256 = {
    'parent': '2af51093114c8180f7539879f218ec9cab96098a682e6c37538f716f58c18df2',
    'candidate': '7b0ce49b31f997f1388c7b9712c39c51159a7cbf826ad7bb472454843c4c5e61',
}


def read_design(label):
    contents = (HERE / f'{label}.json').read_bytes()
    if hashlib.sha256(contents).hexdigest() != SHA256[label]:
        raise ValueError(f'{label} parameter file has a different SHA-256')
    params = json_utils.pytree_from_json(contents.decode('utf-8'))
    mask = params['density_metasurface']
    pixels = np.asarray(mask.array)
    if pixels.shape != (200, 200) or not np.array_equal(pixels, pixels.T):
        raise ValueError(f'{label} fails the grid or diagonal-symmetry constraint')
    if not np.all((pixels == 0) | (pixels == 1)):
        raise ValueError(f'{label} is not binary')
    t = float(params['thickness_metasurface'].array)
    z = float(params['offset_monitor_substrate'].array)
    if not 0.4 <= t <= 0.8 or not 2.0 <= z <= 2.5:
        raise ValueError(f'{label} falls outside the challenge dimensional bounds')
    width, space = imageruler.minimum_length_scale(pixels > 0.5, periodic=mask.periodic)
    if min(width, space) < 10:
        raise ValueError(f'{label} fails the 100 nm class')
    params = jax.tree.map(lambda x: jnp.asarray(x, dtype=jnp.float64), params)
    checks = dict(width_pixels=int(width), spacing_pixels=int(space), thickness_um=t, spacer_um=z)
    return params, checks


def summarize(challenge, waves, transmissions):
    t = jnp.stack([transmissions[w] for w in waves])
    r = BayerResponse(wavelength=jnp.asarray(waves), polar_angle=jnp.asarray(0.0),
                      azimuthal_angle=jnp.asarray(0.0), transmission=t,
                      reflection=jnp.zeros((len(waves), 2)))
    # The official metric reads only wavelength and transmission.
    avg = np.asarray(t).mean(axis=1)
    groups = np.array_split(avg, 3)
    efficiencies = [groups[0][:, 0].mean(), groups[1][:, 1:3].sum(axis=1).mean(),
                    groups[2][:, 3].mean()]
    return dict(wavelengths_um=waves, blue_green_red=[float(x) for x in efficiencies],
                worst_color=float(challenge.eval_metric(r)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--design', choices=tuple(SHA256), help='Score one file. Default scores both.')
    parser.add_argument('--terms', type=int, default=1000, help='Approximate Fourier terms. Archive uses 1000.')
    parser.add_argument('--check-reference', action='store_true',
                        help='Check both wavelength panels against the included 1000-term results.')
    parser.add_argument('--output', type=Path, help='Optional path for machine-readable results.')
    args = parser.parse_args()
    jax.config.update('jax_enable_x64', True)
    jax.config.update('jax_platform_name', 'cpu')
    sim = dataclasses.replace(bayer.BAYER_SIM_PARAMS, approximate_num_terms=args.terms)
    challenge = bayer.bayer_sorter(sim_params=sim)

    @jax.jit
    def transmit(params, wavelength):
        return challenge.component.response(params, wavelength=wavelength)[0].transmission

    scores = {'approximate_fourier_terms': args.terms, 'designs': {}}
    with threadpool_limits(limits=3):
        for label in ([args.design] if args.design else SHA256):
            params, checks = read_design(label)
            transmissions = {}
            for w in (*BANDS, *MIDPOINTS):
                transmissions[w] = np.asarray(transmit(params, jnp.array([w])))[0]
                print(f'{label} at {w:.3f} um complete', flush=True)
            scores['designs'][label] = dict(dimensions=checks,
                benchmark=summarize(challenge, BANDS, transmissions),
                held_out_midpoints=summarize(challenge, MIDPOINTS, transmissions))
    if args.check_reference:
        if args.terms != 1000:
            raise ValueError("The included reference uses the archive's 1000-term setting")
        reference = json.loads((HERE / "measured.json").read_bytes())["designs"]
        for label, measured in scores["designs"].items():
            for panel in ("benchmark", "held_out_midpoints"):
                for key in ("blue_green_red", "worst_color"):
                    np.testing.assert_allclose(measured[panel][key], reference[label][panel][key],
                                               atol=0.00005, rtol=0)
    if args.output:
        args.output.write_text(json.dumps(scores, indent=2) + '\n')
    print(json.dumps(scores, indent=2))


if __name__ == '__main__':
    main()
