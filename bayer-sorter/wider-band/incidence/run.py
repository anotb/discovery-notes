# /// script
# requires-python = "==3.12.*"
# dependencies = [
#   "invrs-gym==1.6.2", "fmmax==1.7.1", "jax==0.12.1", "jaxlib==0.12.1",
#   "numpy==2.5.5", "scipy==1.18.1", "imageruler==0.3.0", "totypes==0.9.1",
#   "refractiveindex2==0.1.1", "threadpoolctl==3.8.0",
# ]
# ///
"""Evaluate the frozen two-direction protocol with the upstream full FMM response."""
import argparse
import ctypes
import dataclasses
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import threading

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--parent", type=Path, default=HERE.parent.parent/"parent.json")
parser.add_argument("--candidate", type=Path, default=HERE.parent/"candidate.json")
parser.add_argument("--out", type=Path, default=HERE/"replay.json")
parser.add_argument("--minutes", type=int, default=35)
parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
args = parser.parse_args()
assert args.minutes > 0
if "--worker" not in sys.argv:
    subprocess.run([sys.executable, str(Path(__file__).resolve()), *sys.argv[1:], "--worker"],
                   timeout=args.minutes*60+5, check=True)
    raise SystemExit
guard = threading.Timer(args.minutes*60, lambda: os._exit(124))
guard.daemon = True
guard.start()

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "3"
os.environ["JAX_PLATFORMS"] = "cpu"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
if os.name == "nt":
    current, system = ctypes.c_size_t(), ctypes.c_size_t()
    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    assert kernel.GetProcessAffinityMask(ctypes.c_void_p(-1), ctypes.byref(current), ctypes.byref(system))
    available = [i for i in range(8*ctypes.sizeof(current)) if current.value & (1<<i)]
    cpus = available[::2][-3:]
    assert kernel.SetProcessAffinityMask(ctypes.c_void_p(-1), ctypes.c_size_t(sum(1<<i for i in cpus)))
elif hasattr(os, "sched_getaffinity"):
    cpus = sorted(os.sched_getaffinity(0))[::2][-3:]
    os.sched_setaffinity(0, cpus)
else:
    cpus = []
    os.environ["XLA_FLAGS"] = "--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=3"

from importlib.metadata import version
import fmmax
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
import numpy as np
from invrs_gym.challenges.bayer import challenge as bayer
from invrs_gym.challenges.bayer.component import BayerResponse
from threadpoolctl import threadpool_limits
from totypes import json_utils

proto_file = HERE/"protocol.json"
protocol = json.loads(proto_file.read_text())
protocol_hash = hashlib.sha256(proto_file.read_bytes().replace(b"\r\n",b"\n")).hexdigest()
assert protocol_hash == "819b0f6e6fff9b1c16077c18e7f2cf434d3051ad70100789816247996cc2a219"
output = args.out
if output.exists():
    r = json.loads(output.read_text())
    assert r["protocol_sha256"] == protocol_hash
else:
    r = {"protocol_sha256":protocol_hash,"rows":{},"summaries":{},"status":"starting"}
r.update(pid=os.getpid(), cpus=cpus, versions={p:version(p) for p in ("jax","jaxlib","invrs-gym","fmmax","scipy","numpy")})
start = time.perf_counter()


def save(status):
    r["status"] = status
    r["worker_seconds"] = round(time.perf_counter()-start, 3)
    temp = output.with_suffix(".tmp")
    temp.write_text(json.dumps(r, indent=2)+"\n", encoding="utf8")
    temp.replace(output)


params = {}
for key, filename in (("parent",args.parent), ("candidate",args.candidate)):
    raw = filename.read_bytes().replace(b"\r\n",b"\n")
    assert hashlib.sha256(raw).hexdigest() == protocol[key+"_sha256"]
    raw_params = json_utils.pytree_from_json(raw.decode())
    design_mask = np.asarray(raw_params["density_metasurface"].array)
    assert design_mask.shape == (200,200) and np.array_equal(design_mask,design_mask.T)
    params[key] = jax.tree.map(lambda a: jnp.asarray(a,dtype=jnp.float64), raw_params)

challenge = bayer.bayer_sorter(sim_params=dataclasses.replace(bayer.BAYER_SIM_PARAMS, approximate_num_terms=1000))
r["actual_terms"] = challenge.component.expansion.num_terms
assert r["actual_terms"] == 997
waves = protocol["wavelengths_nm"]


@jax.jit
def forward(p, wl, th, az):
    ans, _ = challenge.component.response(p, wavelength=wl, polar_angle=th, azimuthal_angle=az)
    return ans.transmission, ans.reflection


def reduce_cases(cases):
    tables = {}
    for name in params:
        t = np.mean([[r["rows"][f"{case}/{w}/{name}"]["quadrants"] for w in waves] for case in cases], axis=0)
        mean = t.mean(axis=1)
        band = [mean[:2,0].mean(), mean[2:4,1:3].sum(axis=1).mean(), mean[4:,3].mean()]
        response = BayerResponse(wavelength=jnp.asarray(waves)/1000, polar_angle=jnp.asarray(0.),
                                 azimuthal_angle=jnp.asarray(0.), transmission=jnp.asarray(t),
                                 reflection=jnp.zeros((len(waves),2)))
        score = float(challenge.eval_metric(response))
        assert np.isclose(score, min(band), rtol=0,atol=1e-12)
        tables[name] = {"blue":band[0],"green":band[1],"red":band[2],"worst":score}
    tables["gain_percentage_points"] = 100*(tables["candidate"]["worst"]-tables["parent"]["worst"])
    return tables


save("running")
with threadpool_limits(limits=3):
    for case,(degt, dega) in protocol["cases_degrees"].items():
        th, az = np.deg2rad([degt, dega])
        wavevector = np.asarray(fmmax.plane_wave_in_plane_wavevector(jnp.asarray(.5),jnp.asarray(th),
                                jnp.asarray(az),jnp.asarray(1.0)))/(2*np.pi/.5)
        want = [np.sin(th)*np.cos(az), np.sin(th)*np.sin(az)]
        assert np.allclose(wavevector, want,rtol=0,atol=1e-12)
        r.setdefault("incident_direction_cosines",{})[case] = wavevector.tolist()
        for w in waves:
            for name in params:
                label = f"{case}/{w}/{name}"
                if r["rows"].get(label,{}).get("valid"):
                    continue
                for attempt in range(2):
                    tick = time.perf_counter()
                    tq, refl = [np.asarray(v)[0] for v in forward(params[name],jnp.asarray([w/1000]),
                                                                    jnp.asarray(th),jnp.asarray(az))]
                    assert tq.shape == (2,4) and refl.shape == (2,)
                    total = tq.sum(axis=1)
                    closure = refl+total
                    valid = np.isfinite(tq).all() and np.isfinite(refl).all() and np.all(np.abs(closure-1)<=.01)
                    valid = bool(valid and np.all(total>=-.001) and np.all(refl>=-.001)
                                 and np.all(total<=1.01) and np.all(refl<=1.01))
                    row = {"quadrants":tq.tolist(),"reflection":refl.tolist(),"transmission":total.tolist(),
                           "closure":closure.tolist(),"valid":valid,"seconds":round(time.perf_counter()-tick,3)}
                    if attempt:
                        row["first_attempt"] = r["rows"][label]
                    r["rows"][label] = row
                    save("running" if valid else "power_balance_flagged")
                    print(label, "T+R",closure,"seconds",row["seconds"],flush=True)
                    if valid:
                        break
                    jax.clear_caches()
                if not valid:
                    save("stopped_after_repeated_power_balance_failure")
                    raise ValueError(f"Repeated energy balance failure at {label}")
        summary = reduce_cases([case])
        r["summaries"][case] = summary
        if case == "normal":
            for name in params:
                err = abs(summary[name]["worst"]-protocol["control"][name+"_normal"])
                if err > protocol["control"]["absolute_score_tolerance"]:
                    save("stopped_normal_score_failure")
                    raise ValueError((name,err))
        save("running")
        print(case, summary, flush=True)
r["summaries"]["off_axis_equal_mean"] = reduce_cases(["plus_x","minus_x"])
save("complete")
print("complete", r["summaries"]["off_axis_equal_mean"], flush=True)
