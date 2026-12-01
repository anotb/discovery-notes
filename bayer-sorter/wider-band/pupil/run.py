# /// script
# requires-python = "==3.12.*"
# dependencies = [
#   "invrs-gym==1.6.2", "fmmax==1.7.1", "jax==0.12.1", "jaxlib==0.12.1",
#   "numpy==2.5.5", "scipy==1.18.1", "imageruler==0.3.0", "totypes==0.9.1",
#   "refractiveindex2==0.1.1", "threadpoolctl==3.8.0",
# ]
# ///
"""Direct diagonal rays for a predeclared nine-node sine-pupil quadrature."""
import argparse
import ctypes
import dataclasses
import hashlib
import inspect
import json
import math
import os
from pathlib import Path
import time

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--rim",action="store_true",help="Replay the separate 667 nm pupil-rim diagnostic.")
parser.add_argument("--out",type=Path,help="Checkpoint file. Defaults to replay.json or replay-rim.json.")
parser.add_argument("--parent",type=Path,default=HERE.parent.parent/"parent.json")
parser.add_argument("--candidate",type=Path,default=HERE.parent/"candidate.json")
parser.add_argument("--archive",type=Path,default=HERE.parent/"incidence/results.json")
args = parser.parse_args()
for key in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key] = "4"
os.environ["JAX_PLATFORMS"] = "cpu"
if os.name == "nt":
    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    curr, all_mask = ctypes.c_size_t(), ctypes.c_size_t()
    assert kernel.GetProcessAffinityMask(ctypes.c_void_p(-1),ctypes.byref(curr),ctypes.byref(all_mask))
    eligible = [i for i in range(8*ctypes.sizeof(curr)) if curr.value & (1<<i)]
    cores = eligible[::2][-4:]
    assert kernel.SetProcessAffinityMask(ctypes.c_void_p(-1),ctypes.c_size_t(sum(1<<i for i in cores)))
elif hasattr(os, "sched_getaffinity"):
    cores = sorted(os.sched_getaffinity(0))[::2][-4:]
    os.sched_setaffinity(0,cores)
else:
    cores=[]
    os.environ["XLA_FLAGS"] = "--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=4"

import jax
jax.config.update("jax_enable_x64",True)
import jax.numpy as jnp
import numpy as np
from invrs_gym.challenges.bayer import challenge as bayer, component
from threadpoolctl import threadpool_limits
from totypes import json_utils

start = time.perf_counter()
config_path = HERE/"protocol.json"
protocol = json.loads(config_path.read_text())
rim_run = args.rim
proto_digest = hashlib.sha256((HERE/"rim-protocol.json" if rim_run else config_path).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
assert proto_digest == ("1375ad3fa30f35dae0bc82f33271cf913ceab1cbf8bd64230344d4863f3e83e3" if rim_run else
                        "09b0efc4a18cde739f473f916d0abccb5a8472fa1e4a08e1b29f0d10303c6da4")
archive_file = args.archive
cardinal = json.loads(archive_file.read_bytes())
archive_digest = hashlib.sha256(archive_file.read_bytes().replace(b"\r\n",b"\n")).hexdigest()
assert archive_digest == "54ae501023909314383eeb8ce0887449161a5b7eb0117c93ff95b31203d5792e"
src = inspect.getsource(component.simulate_color_sorter)
assert hashlib.sha256(src.encode()).hexdigest() == "c3509373ca6afb3b9b15e90944c0ed0570273b19b802b4ce726bf197bcea1903"
old = "    fwd_ambient_start = fwd_ambient_start.at[n, 1].set(1)"
assert src.count(old)==1
new = """
    # FMMax's uniform ambient eigenvectors give Cartesian tangential Hx,Hy.
    # Mix those amplitude columns into unit 3D transverse in-plane and out-of-plane
    # polarizations. All scattering, field and power code below is unmodified.
    ct, cp, sp = jnp.cos(polar_angle), jnp.cos(azimuthal_angle), jnp.sin(azimuthal_angle)
    incident_mix = jnp.stack([jnp.stack([ct*cp, -sp]), jnp.stack([ct*sp, cp])])
    fwd_ambient_start = fwd_ambient_start @ incident_mix
"""
local = dict(component.__dict__)
exec(compile(src.replace(old,old+new),"<official INVRS response with transverse input basis>","exec"),local)
component.simulate_color_sorter = local["simulate_color_sorter"]
ch = bayer.bayer_sorter(sim_params=dataclasses.replace(bayer.BAYER_SIM_PARAMS, approximate_num_terms=1000))

params = {}
for name, f in (("parent",args.parent),("candidate",args.candidate)):
    raw = f.read_bytes().replace(b"\r\n",b"\n")
    assert hashlib.sha256(raw).hexdigest() == protocol[name+"_sha256"]
    p = json_utils.pytree_from_json(raw.decode())
    m = np.asarray(p["density_metasurface"].array)
    assert np.array_equal(m,m.T)
    params[name] = jax.tree.map(lambda v:jnp.asarray(v, dtype=jnp.float64),p)
assert ch.component.expansion.num_terms==997

@jax.jit
def forward(p,w,theta,phi):
    response,_ = ch.component.response(p,wavelength=w,polar_angle=theta,azimuthal_angle=phi)
    return response.transmission,response.reflection

file = args.out or HERE/("replay-rim.json" if rim_run else "replay.json")
if file.exists():
    data=json.loads(file.read_text())
    assert data["protocol_sha256"]==proto_digest
else:
    data={"protocol_sha256":proto_digest,"rows":{},"source_sha256":hashlib.sha256(src.encode()).hexdigest(),
          "cardinal_reference_sha256":archive_digest,"modes":997}
data.update(pid=os.getpid(),cpus=cores)

def save(status):
    data.update(status=status,elapsed_s=round(time.perf_counter()-start,2))
    tmp = file.with_suffix(".tmp")
    tmp.write_text(json.dumps(data,indent=2)+"\n")
    tmp.replace(file)

def one(tilt,az,w,name,ref=None):
    label=f"{tilt}/{az}/{w}/{name}"
    if data["rows"].get(label,{}).get("valid"):
        return
    th,phi=np.deg2rad([tilt,az]);cp,sp,ct,st=np.cos(phi),np.sin(phi),np.cos(th),np.sin(th)
    triad=np.array([[ct*cp,ct*sp,-st],[-sp,cp,0],[st*cp,st*sp,ct]])
    np.testing.assert_allclose(triad @ triad.T,np.eye(3),atol=5e-16)
    for attempt in range(2):
        tick=time.perf_counter()
        t,r=[np.asarray(v)[0] for v in forward(params[name],jnp.array([w/1000]),
                                                jnp.array(th),jnp.array(phi))]
        assert t.shape==(2,4) and r.shape==(2,)
        total=t.sum(axis=1)
        closure=total+r
        valid = bool(np.isfinite(t).all() and np.isfinite(r).all() and np.all(abs(closure-1)<=.01)
                     and np.all(total>=-.001) and np.all(total<=1.01) and np.all(r>=-.001) and np.all(r<=1.01))
        row={"quadrants":t.tolist(),"reflection":r.tolist(),"closure":closure.tolist(),"valid":valid,
             "seconds":round(time.perf_counter()-tick,3)}
        if ref:
            orig=cardinal["rows"][f"{ref}/{w}/{name}"]
            row["max_archive_abs_error"]=max(np.max(abs(t-np.array(orig["quadrants"]))),
                                            np.max(abs(r-np.array(orig["reflection"]))))
            valid=row["valid"]=bool(valid and row["max_archive_abs_error"]<1e-7)
        if attempt:row["first_attempt"]=data["rows"][label]
        data["rows"][label]=row
        save("running" if valid else "flagged")
        print(label,closure,row.get("max_archive_abs_error"),row["seconds"],flush=True)
        if valid:return
        jax.clear_caches()
    save("stopped_after_repeat")
    raise ValueError(label)

with threadpool_limits(limits=4):
    save("running")
    if rim_run:
        theta_rim = math.degrees(math.asin(math.sqrt(1.5)*math.sin(math.radians(8))))
        for az in (0,180):
            for name in params: one(theta_rim,az,667,name)
    else:
        one(0,0,533,"parent","normal")
        one(8,0,533,"parent","plus_x")
        # Full paired solves, including both independently submitted translated masks.
        for w in protocol["wavelengths_nm"]:
            for az in (45,135,225):
                for name in params:
                    one(8,az,w,name)
save("complete")
