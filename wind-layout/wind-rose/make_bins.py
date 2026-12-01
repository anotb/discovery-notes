# /// script
# requires-python = ">=3.11, <3.15"
# dependencies = ["numpy==2.5.2", "PyYAML==6.0.3"]
# ///
"""Calculate the two 360x20 unweighted power tables with the published functions."""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import time
os.environ["OMP_NUM_THREADS"]="1"
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np

HERE = Path(__file__).resolve().parent
PUB = HERE.parent
sys.path.insert(0,str(PUB))
from upstream import DEFAULT_CACHE, fetch
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--cache",type=Path,default=DEFAULT_CACHE)
parser.add_argument("--out",type=Path,default=HERE/"replay-bins.npz")
args=parser.parse_args()
fetch(args.cache)
MODEL = args.cache / "provided_model.py"
canon = lambda p: hashlib.sha256(p.read_bytes().replace(b"\r\n",b"\n")).hexdigest()
assert canon(MODEL) == "0070928822b12aac25459c5ede8189f0e5e497f281c351c0d3b9eda4d656fbc4"
assert canon(PUB/"coordinates.json")=="2e32180de5c90f8bff6d9c89487ac1d86b27d2ec7a7364f6825908ec2dba15c7"
sys.dont_write_bytecode=True
spec=importlib.util.spec_from_file_location("published",MODEL)
f=importlib.util.module_from_spec(spec)
spec.loader.exec_module(f)

directions,pdir,speeds,cond,*_=f.getWindRoseYAML(args.cache/"iea37-windrose-cs4.yaml")
ci,co,rated,pmax,diam=f.getTurbAtrbtYAML(args.cache/"iea37-10mw.yaml")
base=f.getTurbLocYAML(args.cache/"debo.yaml")[0]
candidate=np.array(json.loads((PUB/"coordinates.json").read_bytes()))
weight=pdir[:,None]*cond
data=dict(directions=directions,speeds=speeds,original_joint_weights=weight)
for name, coords, expected in (("debo",base,2913220.604170285),("frozen",candidate,2915071.673115305)):
    start=time.monotonic()
    power=np.empty(weight.shape)
    for i,direction in enumerate(directions):
        frame=f.WindFrame(coords,direction)
        loss=f.GaussianWake(frame,diam)
        for j,s in enumerate(speeds):
            power[i,j]=f.DirPower(frame,loss,s,ci,co,rated,pmax)/1e6
    total=float(np.sum(power*weight)*8760)
    assert abs(total-expected) < 1e-7
    data[name+"_mw"] = power
    print(name,total,"MWh/year",time.monotonic()-start,"sec",flush=True)
np.savez_compressed(args.out,**data)
