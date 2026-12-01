# /// script
# requires-python = "==3.12.*"
# dependencies = [
#   "invrs-gym==1.6.2", "fmmax==1.7.1", "jax==0.12.1", "jaxlib==0.12.1",
#   "numpy==2.5.5", "scipy==1.18.1", "imageruler==0.3.0", "totypes==0.9.1",
#   "refractiveindex2==0.1.1", "threadpoolctl==3.8.0",
# ]
# ///
"""Direct double-precision invrs-gym evaluations of a frozen pair of Bayer sorters."""
import argparse
import dataclasses
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import sys
import time

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--terms", type=int, default=1400)
parser.add_argument("--threads", type=int, default=4)
parser.add_argument("--seconds", type=float, default=550)
here = Path(__file__).resolve().parent
parser.add_argument("--inputs", type=Path, default=here.parent if (here.parent/"parent.json").exists() else here/"inputs")
parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "audit1400.json")
args = parser.parse_args()
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = str(args.threads)
os.environ["JAX_PLATFORMS"] = "cpu"
import imageruler
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
import numpy as np
from invrs_gym.challenges.bayer import challenge as official
from invrs_gym.challenges.bayer.component import BayerResponse
from threadpoolctl import threadpool_limits
from totypes import json_utils

EXPECTED = {
    "parent": "2af51093114c8180f7539879f218ec9cab96098a682e6c37538f716f58c18df2",
    "candidate": "7b0ce49b31f997f1388c7b9712c39c51159a7cbf826ad7bb472454843c4c5e61",
}
PANELS = {
    "scoring_wavelengths": [433, 533, 633, 467, 567, 667],
    "off_grid": [425, 525, 625, 475, 575, 675],
}


def inspect_designs():
    parameters, details, masks = {}, {}, {}
    for key, digest in EXPECTED.items():
        raw = (args.inputs / (key + ".json")).read_bytes()
        # Git can convert the parent JSON's sole terminal LF to CRLF on Windows.
        canonical = raw[:-2] + b"\n" if raw.endswith(b"\r\n") else raw
        assert hashlib.sha256(canonical).hexdigest() == digest
        p = json_utils.pytree_from_json(raw.decode("utf8"))
        mask = np.asarray(p["density_metasurface"].array)
        assert np.isin(mask, [0, 1]).all()
        assert np.array_equal(mask, mask.T) and mask.shape == (200, 200)
        assert all(p["density_metasurface"].periodic)
        scales = imageruler.minimum_length_scale(mask > 0.5, periodic=(True, True))
        thickness = float(p["thickness_metasurface"].array)
        offset = float(p["offset_monitor_substrate"].array)
        assert .4 <= thickness <= .8 and 2. <= offset <= 2.5
        assert min(scales) >= 10
        masks[key] = mask
        details[key] = dict(sha256=digest, width_spacing_px=list(map(int, scales)),
                            diagonal=True, fill_fraction=float(mask.mean()),
                            thickness_um=thickness, offset_um=offset)
        parameters[key] = jax.tree.map(lambda x: jnp.asarray(x, dtype=jnp.float64), p)
    assert np.array_equal(masks["parent"], np.roll(masks["candidate"], (-5, -5), (0, 1)))
    assert details["parent"]["thickness_um"] == details["candidate"]["thickness_um"]
    return parameters, details


def panel_metrics(wavelengths, rows):
    metrics = {}
    for design in EXPECTED:
        q = np.array([rows[str(w)][design]["transmission"] for w in wavelengths])
        averaged = q.mean(axis=1)
        waves = np.asarray(wavelengths)
        bands = [averaged[waves < 500, 0].mean(),
                 averaged[(waves >= 500) & (waves < 600), 1:3].sum(axis=1).mean(),
                 averaged[waves >= 600, 3].mean()]
        response = BayerResponse(wavelength=jnp.asarray(waves / 1000), polar_angle=jnp.array(0.),
                                 azimuthal_angle=jnp.array(0.), transmission=jnp.asarray(q),
                                 reflection=jnp.zeros((len(waves), 2)))
        metric = float(challenge.eval_metric(response))
        assert abs(metric - min(bands)) < 1e-12
        metrics[design] = dict(blue= float(bands[0]), green=float(bands[1]),
                               red=float(bands[2]), metric=metric)
    metrics["gain_percentage_points"] = 100 * (metrics["candidate"]["metric"] - metrics["parent"]["metric"])
    return metrics


started = time.perf_counter()
params, details = inspect_designs()
challenge = official.bayer_sorter(sim_params=dataclasses.replace(
    official.BAYER_SIM_PARAMS, approximate_num_terms=args.terms))


@jax.jit
def solve(p, wavelength):
    response, _ = challenge.component.response(p, wavelength=wavelength)
    return response.transmission


result = dict(approximate_terms=args.terms, actual_terms=challenge.component.expansion.num_terms,
              backend=jax.default_backend(), x64=jax.config.x64_enabled, threads=args.threads,
              python=sys.version.split()[0], versions={k: importlib.metadata.version(k) for k in
              ("jax", "jaxlib", "numpy", "scipy", "invrs-gym", "fmmax", "imageruler", "totypes", "refractiveindex2",
               "threadpoolctl")}, designs=details, predeclared_wavelengths_nm=PANELS, rows={}, panels={})


def save():
    result["wall_seconds"] = time.perf_counter() - started
    temporary = args.out.with_suffix(".tmp")
    temporary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
    temporary.replace(args.out)


with threadpool_limits(limits=args.threads):
    for name, wavelengths in PANELS.items():
        for w in wavelengths:
            row = {}
            for design, p in params.items():
                if time.perf_counter() - started >= args.seconds:
                    save()
                    sys.exit(0)
                begin = time.perf_counter()
                q = np.asarray(solve(p, jnp.array([w / 1000], dtype=jnp.float64)))[0]
                row[design] = dict(transmission=q.tolist(), seconds=time.perf_counter() - begin)
                result["rows"][str(w)] = row
                save()
                print(w, design, np.round(q.mean(0), 7), round(row[design]["seconds"], 2), flush=True)
            prefix = wavelengths[:wavelengths.index(w)+1]
            if len(prefix) == 3:
                result["panels"][name+"_lower_triplet"] = panel_metrics(prefix, result["rows"])
                save()
        result["panels"][name] = panel_metrics(wavelengths, result["rows"])
        print(name, result["panels"][name], flush=True)
        save()
