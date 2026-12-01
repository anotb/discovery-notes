# /// script
# requires-python = ">=3.11, <3.15"
# dependencies = ["numpy==2.5.2", "PyYAML==6.0.3"]
# ///
"""Independent upstream replay at every benchmark direction and every halfway direction."""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np

HERE=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument("--candidate",type=Path,default=HERE/"coordinates-2b7db095.json")
parser.add_argument("--archive",type=Path,required=True)
parser.add_argument("--out",type=Path,required=True)
args=parser.parse_args()
archive=args.archive
path=archive/"src/physics-models/provided_model.py"
sha=lambda p:hashlib.sha256(p.read_bytes().replace(b"\r\n",b"\n")).hexdigest()
assert sha(path)=="0070928822b12aac25459c5ede8189f0e5e497f281c351c0d3b9eda4d656fbc4"
spec=importlib.util.spec_from_file_location("official",path)
f=importlib.util.module_from_spec(spec);spec.loader.exec_module(f)
assert sha(args.candidate)=="2b7db095169e3bfce44381c1af987c5ba8575deadb83f5999773a7a951472255"
base=archive/"results/optimization-results/debo.yaml"
rose=archive/"src/input-files/wind/iea37-windrose-cs4.yaml"
turbine=archive/"src/input-files/turbines/iea37-10mw.yaml"
assert sha(rose)=="5dd4a697dcf6ad49699c9054e06614b73292e48a89d33678501a3dad305879bb"
assert sha(turbine)=="3ff132ad619f5b978718ec203b88f5850b86bb17d879f381e757a54d391568b9"
assert sha(base)=="fab704ba71aedebc79f91e5341cada67ef3fd4bff7a0ebea04c8ed47846d3c99"
deg,weights,speeds,p,*_=f.getWindRoseYAML(rose)
ci,co,rated,rpower,dia=f.getTurbAtrbtYAML(turbine)
coords=(f.getTurbLocYAML(base)[0],np.array(json.loads(args.candidate.read_bytes())))
extra=np.array([157.96,157.97])
all_deg=np.r_[deg,deg+0.5,extra]
low=np.floor(all_deg).astype(int);alpha=(all_deg-low)[:,None]
condition=(1-alpha)*p[low]+alpha*p[(low+1)%360]
# Flat weights return the per-direction annualized conditional yield directly.
# Multiplying the first 360 outputs by the original frequencies restores original AEP.
def evaluate(x):
    return f.calcAEPcs3(x,np.ones(len(all_deg)),speeds,condition,all_deg,dia,ci,co,rated,rpower)

for i,tag in enumerate(("debo","candidate")):
    e=evaluate(coords[i])
    if i==0:a=e
    else:b=e
    print(tag,float(weights@e[:360]),"MWh/year",flush=True)
gain=b-a
assert abs(weights@a[:360]-2913220.604170285)<1e-7
true_c=condition[:360].sum(axis=1)
integer=gain[:360]/true_c
mid=gain[360:720]/condition[360:720].sum(axis=1)
small=int(np.argmin(integer))
negative=np.flatnonzero(mid<0)
result={"candidate_sha256":sha(args.candidate),"original_aep_mwh":float(weights@a[:360]),
        "candidate_aep_mwh":float(weights@b[:360]),"total_gain_mwh":float(weights@gain[:360]),
        "n_positive":int(np.sum(integer>0)),"min_direction_deg":small,
        "min_conditional_mwh_per_year":float(integer.min()),"min_conditional_kw":float(integer.min()/8.76),
        "integer_raw_conditional_gain_mwh":gain[:360].tolist(),
        "integer_normalized_conditional_gain_mwh":integer.tolist(),
        "halfway_min_conditional_mwh_per_year":float(mid.min()),"halfway_argmin_deg":float(all_deg[360+np.argmin(mid)]),
        "halfway_n_positive":int(np.sum(mid>0)),"halfway_losses":[[float(all_deg[360+j]),float(mid[j])] for j in negative],
        "finer_examples":{str(x):float(val) for x,val in zip(extra,gain[720:]/condition[720:].sum(axis=1))}}
args.out.write_text(json.dumps(result,indent=2)+"\n")
print({k:v for k,v in result.items() if not isinstance(v,list)},flush=True)
