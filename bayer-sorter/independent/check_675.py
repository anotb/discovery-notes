"""Check passivity and translation covariance at the anomalous 675 nm wavelength."""
import argparse
import dataclasses
import hashlib
import json
import os
from pathlib import Path
import time

for n in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[n]="4"
os.environ["JAX_PLATFORMS"]="cpu"
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
import numpy as np
from invrs_gym.challenges.bayer import challenge as bayer, component
from threadpoolctl import threadpool_limits
from totypes import json_utils

HERE=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--inputs",type=Path,default=HERE.parent if (HERE.parent/"parent.json").exists() else HERE/"inputs")
parser.add_argument("--out",type=Path,default=HERE/"check675.json")
args=parser.parse_args()
hashes={"parent":"2af51093114c8180f7539879f218ec9cab96098a682e6c37538f716f58c18df2",
        "candidate":"7b0ce49b31f997f1388c7b9712c39c51159a7cbf826ad7bb472454843c4c5e61"}
params={}
for name,sha in hashes.items():
    raw=(args.inputs / (name+".json")).read_bytes().replace(b"\r\n",b"\n")
    assert hashlib.sha256(raw).hexdigest()==sha
    params[name]=jax.tree.map(lambda x:jnp.asarray(x,dtype=jnp.float64),json_utils.pytree_from_json(raw.decode()))
translated=dict(params["parent"])
translated["offset_monitor_substrate"]=params["candidate"]["offset_monitor_substrate"]


def quadrant_means(flux):
    return np.stack([flux[i:i+100,j:j+100,:].mean(axis=(0,1))/4
                     for i,j in ((0,0),(0,100),(100,0),(100,100))],axis=-1)


started=time.perf_counter()
results={"wavelength_nm":675,"hashes":hashes,"rows":{}}
with threadpool_limits(limits=4):
    for terms,configurations in [(1400,[("parent_at_candidate_depth",translated)]),
                                 (1200,list(params.items()))]:
        c=bayer.bayer_sorter(sim_params=dataclasses.replace(bayer.BAYER_SIM_PARAMS,
                                                            approximate_num_terms=terms))
        @jax.jit
        def forward(p,w):
            r,aux=c.component.response(p,wavelength=w)
            return r.transmission,r.reflection,aux[component.POYNTING_FLUX_XY]
        for name,p in configurations:
            begin=time.perf_counter()
            t,r,flux=[np.asarray(v)[0] for v in forward(p,jnp.array([.675]))]
            reference=quadrant_means(flux)
            normalize=t.sum(axis=1)/reference.sum(axis=1)
            ref=reference*normalize[:,None]
            assert np.max(np.abs(ref-t))<1e-12
            row=dict(terms=c.component.expansion.num_terms,quadrants=t.tolist(),reflectance=r.tolist(),
                     total_transmission=t.sum(axis=1).tolist(),R_plus_T=(r+t.sum(axis=1)).tolist(),
                     solver_seconds=time.perf_counter()-begin)
            if name=="parent_at_candidate_depth":
                shifted=quadrant_means(np.roll(flux,(5,5),(0,1)))*normalize[:,None]
                assert np.allclose(shifted.sum(axis=1),t.sum(axis=1),atol=1e-12,rtol=0)
                row["candidate_via_translation"]=shifted.tolist()
                row["candidate_red_via_translation"]=float(shifted[:,3].mean())
            results["rows"][str(terms)+"_"+name]=row
            results["wall_seconds"]=time.perf_counter()-started
            args.out.write_text(json.dumps(results,indent=2)+"\n",encoding="utf8")
            print(name,terms,row,flush=True)
