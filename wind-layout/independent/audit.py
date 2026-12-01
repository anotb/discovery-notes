# /// script
# requires-python = ">=3.11,<3.15"
# dependencies = ["numpy==2.5.2", "PyYAML==6.0.3"]
# ///
"""Re-evaluate the frozen layout and archived DEBO with the original, hash-pinned AEP calculator."""
import argparse
import csv
from fractions import Fraction as F
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import sys
import time

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
PINS = {
    "src/physics-models/provided_model.py": "0070928822b12aac25459c5ede8189f0e5e497f281c351c0d3b9eda4d656fbc4",
    "results/optimization-results/debo.yaml": "fab704ba71aedebc79f91e5341cada67ef3fd4bff7a0ebea04c8ed47846d3c99",
    "src/input-files/wind/iea37-windrose-cs4.yaml": "5dd4a697dcf6ad49699c9054e06614b73292e48a89d33678501a3dad305879bb",
    "src/input-files/turbines/iea37-10mw.yaml": "3ff132ad619f5b978718ec203b88f5850b86bb17d879f381e757a54d391568b9",
    "src/input-files/farms/iea37-boundary-cs4.yaml": "3e7cbe4701395feadb0d03538403168606ffb0077ae905c195c79e5ba7d2b038",
}
FROZEN = "2e32180de5c90f8bff6d9c89487ac1d86b27d2ec7a7364f6825908ec2dba15c7"


def digest(source):
    return hashlib.sha256(source.read_bytes().replace(b"\r\n",b"\n")).hexdigest()


def pair_sq(p,q):
    return (p[0]-q[0])**2+(p[1]-q[1])**2


def sign_dist(p, ring):
    x,y=p
    inside=False
    nearest=None
    for (xa,ya),(xb,yb) in zip(ring,ring[1:]+ring[:1]):
        dx,dy=xb-xa,yb-ya
        if (ya>y)!=(yb>y) and x<xa+dx*(y-ya)/dy:
            inside=not inside
        t=max(F(0),min(F(1),((x-xa)*dx+(y-ya)*dy)/(dx*dx+dy*dy)))
        dsq=pair_sq(p,(xa+t*dx,ya+t*dy))
        nearest=dsq if nearest is None else min(nearest,dsq)
    return (1 if inside else -1)*nearest


def signed_length(sq):
    return math.copysign(math.sqrt(float(abs(sq))),float(sq))


def rounding_control(xy, polygons):
    controls={}
    for digits in (2,1,0):
        step=10**digits
        rounded=[tuple(F(round(v*step),step) for v in p) for p in xy]
        inside=[max(sign_dist(p,ring) for ring in polygons.values()) for p in rounded]
        d2=[pair_sq(p,q) for i,p in enumerate(rounded) for q in rounded[:i]]
        controls[str(digits)]=dict(min_signed_boundary_m=signed_length(min(inside)),
                                   outside=sum(s<0 for s in inside),
                                   min_signed_spacing_m=math.sqrt(float(min(d2)))-396,
                                   spacing_violations=sum(s<396**2 for s in d2))
    return controls


def verify(name, source, archive, workspace, official):
    dml=archive/"results/optimization-results/debo.yaml"
    if source.suffix.lower()==".json":
        xy=json.loads(source.read_bytes(),parse_float=F)
        doc=yaml.safe_load(dml.read_text())
        doc["definitions"]["position"]["items"]=[[float(x),float(y)] for x,y in xy]
        doc["definitions"]["plant_energy"]["properties"]["annual_energy_production"]["default"]=None
        fn=workspace/f"{name}-for-calculator.yaml"
        fn.write_text(yaml.safe_dump(doc,sort_keys=False),encoding="utf8")
    else:
        doc=yaml.safe_load(source.read_text())
        xy=yaml.load(source.read_text(),Loader=yaml.BaseLoader)["definitions"]["position"]["items"]
        fn=source
    xy=[tuple(F(str(q)) for q in row) for row in xy]
    assert len(xy)==81
    pfile=archive/"src/input-files/farms/iea37-boundary-cs4.yaml"
    g=yaml.load(pfile.read_text(),Loader=yaml.BaseLoader)["boundaries"]
    polygons={k:[tuple(F(q) for q in p) for p in ring] for k,ring in g.items()}
    if name == "frozen":
        report=rounding_control(xy, polygons)
        (workspace/"coordinate-rounding.json").write_text(json.dumps(report,indent=2)+"\n")
    margins=[[signed_length(sign_dist(p,ring)) for ring in polygons.values()] for p in xy]
    best=[max(row) for row in margins]
    allocation={k:0 for k in g}
    for row in margins: allocation[list(g)[np.argmax(row)]]+=1
    with (workspace/f"{name}-boundaries.csv").open("w",newline="") as f:
        writer=csv.writer(f);writer.writerow(["turbine_1based",*g,"max_signed_boundary_m"])
        writer.writerows([i+1,*row,best[i]] for i,row in enumerate(margins))
    distances=[(i+1,j+1,pair_sq(xy[i],xy[j])) for i in range(len(xy)) for j in range(i)]
    closest=min(distances,key=lambda t:t[2]);min_spacing=math.sqrt(float(closest[2]))
    with (workspace/f"{name}-pair-spacing.csv").open("w",newline="") as f:
        writer=csv.writer(f);writer.writerow(["turbine_i_1based","turbine_j_1based","margin_over_396m"])
        writer.writerows((i,j,math.sqrt(float(sq))-396.) for i,j,sq in distances)
    results=dict(name=name,coordinate_source_sha256_lf=digest(source),
                 turbine_count=len(xy),allocation_nearest_or_containing_region=allocation,
                 boundary_violations_1based=[i+1 for i,margin in enumerate(best) if margin<0],
                 on_boundary_1based=[i+1 for i,margin in enumerate(best) if margin==0],
                 min_signed_boundary_m=min(best),min_signed_spacing_m=min_spacing-396,
                 closest_pair_1based=list(closest[:2]), min_turbine_distance_m=min_spacing,
                 spacing_violations=sum(sq<396**2 for i,j,sq in distances),
                 source_yaml_default_mwh=doc["definitions"]["plant_energy"]["properties"]["annual_energy_production"]["default"])
    print("geometry",json.dumps(results),flush=True)
    os.chdir(archive/"src/physics-models")
    t=time.perf_counter()
    directional=official.calculate_aep(str(fn))
    assert directional.shape==(360,)
    results["aep_mwh"]=float(np.sum(directional))
    results["aep_gwh"]=results["aep_mwh"]/1000
    results["wall_s"]=time.perf_counter()-t
    (workspace/f"{name}-directional.json").write_text(json.dumps(directional.tolist())+"\n")
    (workspace/f"{name}-verified.json").write_text(json.dumps(results,indent=2)+"\n")
    print("AEP",results["aep_mwh"],"MWh",results["wall_s"],"s",flush=True)
    assert not results["boundary_violations_1based"] and not results["spacing_violations"]
    return results


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive",type=Path,required=True,help="Root of the Thomas et al. repository checkout.")
    cli.add_argument("--out",type=Path,required=True,help="Directory for per-layout geometry and directional AEP files.")
    cli.add_argument("--candidate",type=Path,default=HERE.parent/"coordinates.json")
    args=cli.parse_args()
    archive=args.archive.resolve()
    out=args.out.resolve()
    candidate=args.candidate.resolve()
    for path, expected in PINS.items():
        if digest(archive/path) != expected:
            raise ValueError(f"Source checksum mismatch: {path}")
    if digest(candidate) != FROZEN:
        raise ValueError("Frozen candidate checksum mismatch")
    out.mkdir(exist_ok=True,parents=True)
    sys.dont_write_bytecode=True
    spec=importlib.util.spec_from_file_location("official_model",archive/"src/physics-models/provided_model.py")
    official=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(official)
    base=verify("debo",archive/"results/optimization-results/debo.yaml",archive,out,official)
    proposed=verify("frozen",candidate,archive,out,official)
    print("Gain in modeled MWh/year:",proposed["aep_mwh"]-base["aep_mwh"])
