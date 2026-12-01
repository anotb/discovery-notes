# /// script
# requires-python = "==3.12.*"
# dependencies = [
#   "invrs-gym==1.6.2", "fmmax==1.7.1", "jax==0.12.1", "jaxlib==0.12.1",
#   "numpy==2.5.5", "scipy==1.18.1", "imageruler==0.3.0", "totypes==0.9.1",
#   "refractiveindex2==0.1.1", "threadpoolctl==3.8.0",
# ]
# ///
"""Score frozen Bayer designs on the predeclared six-wavelength validation panel."""
import argparse
import dataclasses
import hashlib
import json
import os
from pathlib import Path
import time

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--parent", type=Path, default=HERE.parent.parent / "parent.json")
parser.add_argument("--candidate", type=Path, default=HERE.parent / "candidate.json")
parser.add_argument("--out", type=Path, default=HERE / "results.json")
args = parser.parse_args()
for label in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[label] = "4"
os.environ["JAX_PLATFORMS"] = "cpu"
if os.name == "nt":
    import ctypes
    k = ctypes.WinDLL("kernel32", use_last_error=True)
    current, machine = ctypes.c_size_t(), ctypes.c_size_t()
    handle = ctypes.c_void_p(-1)
    assert k.GetProcessAffinityMask(handle, ctypes.byref(current), ctypes.byref(machine))
    available = [i for i in range(8 * ctypes.sizeof(current)) if current.value & (1 << i)]
    chosen = (available[::2] + available[1::2])[:4]
    assert k.SetProcessAffinityMask(handle, ctypes.c_size_t(sum(1 << i for i in chosen)))
elif hasattr(os, "sched_getaffinity"):
    available = sorted(os.sched_getaffinity(0))
    chosen = (available[::2] + available[1::2])[:4]
    os.sched_setaffinity(0, chosen)
import imageruler
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
import numpy as np
from invrs_gym.challenges.bayer import challenge as bayer
from invrs_gym.challenges.bayer.component import BayerResponse
from threadpoolctl import threadpool_limits
from totypes import json_utils

raw_protocol = (HERE / "protocol.json").read_bytes()
protocol_hash = hashlib.sha256(raw_protocol).hexdigest()
if protocol_hash != "9fafec6b9d4f57470add5e95537435733ef163f793acf6e908aa35d8e0b15de9":
    raise ValueError("Predeclared protocol file checksum mismatch.")
protocol = json.loads(raw_protocol)
result = {"protocol_sha256": protocol_hash,"approximate_terms": protocol["fourier_terms_requested"],
          "inputs": {}, "rows": {}, "panels": {}}
params, masks = {}, {}
for name in ("candidate","parent"):
    raw = getattr(args, name).read_bytes().replace(b"\r\n", b"\n")
    digest = hashlib.sha256(raw).hexdigest()
    assert digest == protocol[name+"_sha256"]
    p = json_utils.pytree_from_json(raw.decode("utf8"))
    d = p["density_metasurface"]
    mask = np.asarray(d.array)
    assert mask.shape == (200,200) and np.isin(mask,[0,1]).all() and np.array_equal(mask,mask.T)
    assert all(d.periodic)
    width, gap = imageruler.minimum_length_scale(mask > .5, periodic=d.periodic)
    h = float(p["thickness_metasurface"].array)
    z = float(p["offset_monitor_substrate"].array)
    assert min(width,gap) >= 10 and .4 <= h <= .8 and 2. <= z <= 2.5
    result["inputs"][name] = {"sha256": digest, "width_px": int(width), "gap_px": int(gap),
                               "thickness_um": h, "detector_um": z}
    params[name] = jax.tree.map(lambda value: jnp.asarray(value, dtype=jnp.float64),p)
    masks[name] = mask
assert np.array_equal(np.roll(masks["parent"], (6,6),(0,1)), masks["candidate"])
challenge = bayer.bayer_sorter(sim_params=dataclasses.replace(bayer.BAYER_SIM_PARAMS,
                                             approximate_num_terms=protocol["fourier_terms_requested"]))
result["actual_terms"] = challenge.component.expansion.num_terms


@jax.jit
def forward(p, wl):
    r, _ = challenge.component.response(p, wavelength=wl)
    return r.transmission, r.reflection


def save():
    result["seconds"] = time.perf_counter() - began
    temp = args.out.with_suffix(".tmp")
    temp.write_text(json.dumps(result,indent=2) + "\n",encoding="utf8")
    temp.replace(args.out)


began = time.perf_counter()
waves = protocol["wavelengths_nm"]
with threadpool_limits(limits=4):
    for w in waves:
        for name in ("parent","candidate"):
            tick = time.perf_counter()
            trans, refl = [np.asarray(a)[0] for a in forward(params[name],jnp.array([w/1000]))]
            row = dict(quadrants=trans.tolist(), reflection=refl.tolist(),
                       transmission=trans.sum(axis=-1).tolist(),
                       closure=(trans.sum(axis=-1)+refl).tolist(), seconds=time.perf_counter()-tick)
            result["rows"].setdefault(str(w),{})[name] = row
            save()
            print(w,name,row["closure"],flush=True)

for name in ("parent","candidate"):
    t = np.array([result["rows"][str(w)][name]["quadrants"] for w in waves])
    r = np.array([result["rows"][str(w)][name]["reflection"] for w in waves])
    response = BayerResponse(wavelength=jnp.array(waves)/1000, polar_angle=jnp.array(0.),
                             azimuthal_angle=jnp.array(0.), transmission=jnp.array(t), reflection=jnp.array(r))
    averaged = t.mean(axis=1)
    bgr = [averaged[:2,0].mean(),averaged[2:4,1:3].sum(axis=1).mean(),averaged[4:,3].mean()]
    metric = float(challenge.eval_metric(response))
    assert abs(min(bgr)-metric) < 1e-12
    result["panels"][name] = dict(blue_green_red=bgr, score=metric,
               maximum_absolute_energy_closure_residual=float(np.max(abs(t.sum(axis=-1)+r-1))))
result["gain_percentage_points"] = 100 * (result["panels"]["candidate"]["score"]-result["panels"]["parent"]["score"])
save()
print(result["panels"],result["gain_percentage_points"],flush=True)
