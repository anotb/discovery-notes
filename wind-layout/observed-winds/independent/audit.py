# /// script
# requires-python = ">=3.11,<3.15"
# dependencies = ["numpy==2.5.2", "PyYAML==6.0.3"]
# ///
"""Independent native-bearing replay of the 120 m RVO ten-minute observations."""
import argparse
import csv
from collections import Counter,defaultdict
from datetime import datetime,timezone,timedelta
import hashlib
import importlib.util
import json
from math import isfinite
import os
from pathlib import Path
import sys
from time import perf_counter
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
import yaml

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
parser=argparse.ArgumentParser()
parser.add_argument("--rvo",type=Path,default=ROOT/"rvo")
parser.add_argument("--manifest",type=Path,default=ROOT/"rvo_manifest.json")
parser.add_argument("--archive",type=Path,required=True)
parser.add_argument("--nominal",type=Path,default=ROOT/"inputs/nominal.json")
parser.add_argument("--angular",type=Path,default=ROOT/"inputs/all_bearing.json")
parser.add_argument("--out",type=Path,default=HERE/"replay.json")
args=parser.parse_args()
def raw_hash(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def hash_lf(path):return hashlib.sha256(path.read_bytes().replace(b"\r\n",b"\n")).hexdigest()
assert hash_lf(args.nominal)=="2e32180de5c90f8bff6d9c89487ac1d86b27d2ec7a7364f6825908ec2dba15c7"
assert hash_lf(args.angular)=="6ee01842d51ebeaab3ad8de593e32059badb8ced2a506063f7d4a91210f9f6c7"
debo=args.archive/"results/optimization-results/debo.yaml"
assert hash_lf(debo)=="fab704ba71aedebc79f91e5341cada67ef3fd4bff7a0ebea04c8ed47846d3c99"
model=args.archive/"src/physics-models/provided_model.py"
assert hash_lf(model)=="0070928822b12aac25459c5ede8189f0e5e497f281c351c0d3b9eda4d656fbc4"
sys.dont_write_bytecode=True
spec=importlib.util.spec_from_file_location("original",model);official=importlib.util.module_from_spec(spec)
spec.loader.exec_module(official)
layouts=[np.array(yaml.safe_load(debo.read_bytes())["definitions"]["position"]["items"]),
         np.array(json.loads(args.nominal.read_bytes())),np.array(json.loads(args.angular.read_bytes()))]


def read_site(site,manifest):
    samples=defaultdict(list)
    files=[]
    invalid_fields=Counter()
    status_fields=set()
    for a in manifest:
        if a["site"]!=site:continue
        assert len(a["output"])==1
        info=a["output"][0]
        path=args.rvo/info["filename"]
        assert raw_hash(path)==info["sha256"]
        count=0
        with path.open(encoding="latin1",newline="") as f:
            reader=csv.reader(f,delimiter=";")
            for h in reader:
                if h and h[0].strip().upper().startswith("TIMESTAMP"): break
            h=[v.strip() for v in h]
            assert h[0].endswith("UTC")
            status_fields.update(x for x in h if any(s in x.lower() for s in ("valid","qual","flag","qc")))
            i=h.index("WindDir120m deg");j=h.index("WindSpeed120mh m/s")
            for row in reader:
                if not row or not row[0].strip():continue
                t=datetime.fromisoformat(row[0].strip().replace("Z","+00:00"))
                assert t.utcoffset()==timedelta(0) and t.minute%10==t.second==t.microsecond==0
                d,v=map(float,(row[i],row[j]))
                good_d=isfinite(d) and 0<=d<=360
                good_v=isfinite(v) and 0<=v<100
                if not good_d or not good_v:invalid_fields[(good_d,good_v)]+=1
                samples[t].append(((d,v) if good_d and good_v else None,path.name))
                count+=1
        files.append({"name":path.name,"sha256":info["sha256"],"raw_rows":count})
    no_pair=conflict=duplicates=overlap=0
    clean={}; choices={"original":{},"recalculated":{}}
    for t,rows in samples.items():
        duplicates+=len(rows)-1
        overlap+=len(rows)>1
        good={val for val,name in rows if val is not None}
        if len(good)==1:clean[t]=good.pop()
        elif good:
            conflict+=1
            for val,name in rows:
                if val is not None:
                    version="recalculated" if "recalculated" in name.lower() else "original"
                    assert t not in choices[version]
                    choices[version][t]=val
        else:no_pair+=1
    dates=sorted(samples);valid=sorted(clean)
    duration=int((dates[-1]-dates[0]).total_seconds()//600)+1
    return clean,choices,{"site":site,"files":files,"n_files":len(files),"raw_rows":sum(x["raw_rows"] for x in files),
                  "duplicated_time_slots":overlap,"repeat_rows":duplicates,"unique_slots":len(dates),
                  "conflicting_valid_pairs_excluded":conflict,"no_numeric_pair":no_pair,"usable":len(valid),
                  "missing_from_span":duration-len(dates),"span_slots":duration,
                  "coverage_fraction":len(valid)/duration,"valid_fraction_reported":len(valid)/len(dates),
                  "first":dates[0].isoformat(),"last":dates[-1].isoformat(),
                  "usable_hours":len(valid)/6,"extra_quality_flag_fields":sorted(status_fields),
                  "invalid_fields_in_raw_rows":{str(k):v for k,v in invalid_fields.items()}}


def independent_powers(xy,d,v):
    unique,inv=np.unique(d,return_inverse=True)
    diff=xy[:,None,:]-xy[None,:,:]
    dx,dy=diff[:,:,0],diff[:,:,1]
    remain=np.empty((len(unique),len(xy)))
    # The flow is towards the south at a 0-degree (from north) bearing, and west at 90.
    for start in range(0,len(unique),18):
        theta=np.deg2rad(unique[start:start+18,None,None])
        along=-np.sin(theta)*dx-np.cos(theta)*dy
        across=np.cos(theta)*dx-np.sin(theta)*dy
        width=198/np.sqrt(8)+0.0324555*np.maximum(0,along)
        squared=np.where(along>0, (1-np.sqrt(1-198**2/(9*width*width)))**2 *
                         np.exp(-(across/width)**2), 0)
        remain[start:start+len(theta)]=1-np.sqrt(squared.sum(axis=2))
    powers=np.empty(len(v))
    for start in range(0,len(v),2000):
        vv=v[start:start+2000,None]*remain[inv[start:start+2000]]
        p=10*np.clip((vv-4)/7,0,1)**3
        p[vv>=25]=0
        powers[start:start+len(vv)]=p.sum(axis=1)
    return powers


def comparison(p):
    result={}
    for index,name in ((1,"nominal"),(2,"angular")):
        delta=p[index]-p[0]
        result[name]={"annualized_gain_mwh8760":float(np.mean(delta)*8760),
                      "sample_gain_mwh":float(np.sum(delta)/6),
                      "mean_gain_kw":float(np.mean(delta)*1000),
                      "positive":int(np.sum(delta>1e-8)),"negative":int(np.sum(delta< -1e-8))}
        assert abs(result[name]["annualized_gain_mwh8760"] * len(delta)/(6*8760)
                   -result[name]["sample_gain_mwh"])<1e-7
    result["baseline_mwh8760"]=float(p[0].mean()*8760)
    return result


start=perf_counter()
manifest=json.loads(args.manifest.read_bytes())
assert len(manifest)==23
report={"geometry_sha256":{"DEBO_lf":hash_lf(debo),"nominal":hash_lf(args.nominal),"angular":hash_lf(args.angular)},
        "sites":{}}
for_overlap={}
for site in (1,2):
    good,choices,meta=read_site(site,manifest)
    times=sorted(good)
    d,v=np.array([good[t] for t in times]).T
    power=np.array([independent_powers(layout,d,v) for layout in layouts])
    meta["paired"]=comparison(power)
    if meta["conflicting_valid_pairs_excluded"]:
        meta["overlap_revision_sensitivity"]={}
        for version,records in choices.items():
            assert len(records)==meta["conflicting_valid_pairs_excluded"]
            dc,vc=np.array(list(records.values())).T
            addition=np.array([independent_powers(layout,dc,vc) for layout in layouts])
            meta["overlap_revision_sensitivity"][version]=comparison(np.hstack((power,addition)))
    meta["speeds_m_s_range"]=[float(v.min()),float(v.max())]
    meta["bearings_range_deg"]=[float(d.min()),float(d.max())]
    meta["distinct_bearings"]=len(np.unique(d));meta["zero_speed"]=int((v==0).sum())
    # Same real records for all three layouts, with broad speed and timeline coverage.
    sample=np.unique(np.r_[np.linspace(0,len(v)-1,10).round().astype(int),
                           np.argsort(v)[np.linspace(0,len(v)-1,9).round().astype(int)],
                           np.argsort(power[2]-power[0])[[0,-1]]])
    err=0.;cases=[]
    for j in sample:
        delta=[]
        for i,layout in enumerate(layouts):
            frame=official.WindFrame(layout,d[j])
            calc=official.DirPower(frame,official.GaussianWake(frame,198.),v[j],4.,25.,11.,1e7)/1e6
            err=max(err,abs(calc-power[i,j]))
            delta.append(float(calc))
        cases.append(dict(timestamp=times[j].isoformat(),direction=float(d[j]),speed=float(v[j]),
                          upstream_mw=delta))
    assert err<1e-8
    meta.update(native_spot_checks=cases,max_native_discrepancy_mw=err)
    report["sites"][str(site)]=meta
    for_overlap[site]=(times,power)
    print(site,len(times),meta["paired"],err,flush=True)
common=set(for_overlap[1][0]) & set(for_overlap[2][0])
out={"n":len(common),"first":min(common).isoformat(),"last":max(common).isoformat()}
for site,(times,p) in for_overlap.items():
    ix=[i for i,t in enumerate(times) if t in common]
    out[str(site)]=comparison(p[:,ix])
report["common_utc_slots"]=out
args.out.write_text(json.dumps(report,indent=2)+"\n")
print("common",out,"elapsed",perf_counter()-start,flush=True)
