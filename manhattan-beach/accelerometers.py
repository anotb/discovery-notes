"""An out-of-sample waveform test on strong-motion instruments at eight sites.

No station in this script was used to find either candidate. The six nearest
NSMP stations with one representative instrument location per site were chosen
using EarthScope channel metadata. Two additional CI accelerometer sites are
also requested. Candidate scores never decide whether a reference is usable.
"""

from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np
from obspy import read
import requests
from scipy.signal import butter, sosfiltfilt

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
DATA.mkdir(exist_ok=True)
TEMPLATES = {
    "a": ("2026-11-28T21:16:29.590", "2026-11-28T21:53:09.920","ci41581736",2.78),
    "c": ("2026-11-28T23:15:58.190", "2026-11-28T23:32:02.480","ci41581936",2.60),
}
# Distances in km to the sequence centre (33.85N, 118.46W). Each listed site
# contributes at most one vote regardless of sensor count.
STATIONS = {
    "NP.5499.--":10.7, "NP.5411.--":12.3, "NP.710.AB":15.3,
    "NP.5429.--":20.6, "NP.5082.01":22.5, "NP.5485.01":22.8,
    "CI.MIS.00":16.7, "CI.Q0074.01":9.0,
}
BASE = "https://service.scedc.caltech.edu/fdsnws/dataselect/1/query"

def sec(value):
    return datetime.fromisoformat(value).replace(tzinfo=timezone.utc).timestamp()

def iso(t):
    return datetime.fromtimestamp(t,timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%f")

def trace(station,t):
    net,sta,loc=station.split(".")
    p=DATA/f"{station}_{round(t*100)}.ms"
    if not p.exists():
        query={"net":net,"sta":sta,"loc":loc,"cha":"HN?","starttime":iso(t-100),"endtime":iso(t+100)}
        r=requests.get(BASE,params=query,timeout=55)
        r.raise_for_status()
        if r.status_code==204:
            return None
        p.write_bytes(r.content)
    st=read(str(p)); result={}
    for tr in st:
        fs=tr.stats.sampling_rate
        if fs < 40:continue
        offset=tr.stats.starttime.timestamp-t
        raw=np.asarray(tr.data,dtype=float)
        sos=butter(3,[4.,15.],btype="bandpass",output="sos",fs=fs)
        a=sosfiltfilt(sos,raw)
        grid=np.arange(-95,95,.02)
        if offset > -95 or offset+(len(a)-1)/fs < 95:continue
        result[tr.stats.channel[-1]]=np.interp(grid,offset+np.arange(len(a))/fs,a)
    return result

def analyze_station(station,t0,t1):
    ref=trace(station,t0); cand=trace(station,t1)
    if not ref or not cand:return {"station":station,"data":"absent"}
    ch=sorted(ref.keys()&cand.keys())
    if len(ch)!=3:return {"station":station,"data":"incomplete","channels":ch}
    dist=np.hypot(STATIONS[station],12.)
    start=dist/6.0-.8
    end=dist/3.3+2.5
    # Preserve relative component amplitudes. Remove the mean of each component.
    i,j=round((95+start)*50),round((95+end)*50)
    def samples(obj,offset):
        z=np.asarray([obj[c][i+offset:j+offset] for c in ch])
        return (z-z.mean(axis=1,keepdims=True)).ravel()
    x=samples(ref,0)
    controls=np.r_[np.arange(-80,-12,.2),np.arange(12,80,.2)]
    subs=[int(round(dt*50)) for dt in controls]
    ref_rms=float(np.linalg.norm(x)/np.median([np.linalg.norm(samples(ref,k)) for k in subs]))
    nn=np.linalg.norm(x)
    def cc(k):
        y=samples(cand,k)
        return np.sum(x*y)/max(nn*np.linalg.norm(y),1e-30)
    bg=np.array([cc(k) for k in subs])
    energy=np.array([np.linalg.norm(samples(cand,k)) for k in subs])
    c0=float(cc(0)); ls=list(range(-5,6))
    cs=np.array([cc(k) for k in ls]); z=int(np.argmax(cs))
    return {"station":station,"data":"ok","components":ch,"reference_rms_ratio":round(ref_rms,2),
            "reference_selected":ref_rms>=3., "candidate_rms_ratio":round(float(np.linalg.norm(samples(cand,0))/np.median(energy)),2),
            "fixed_cc":round(c0,4),"best_lag_s":ls[z]/50,"best_cc":round(float(cs[z]),4),
            "fixed_controls_at_least":int(np.sum(bg>=c0)), "control_offsets":len(bg),
            "relative_coef_at_fixed_lag":round(float((x@samples(cand,0))/(x@x)),4),
            "_background":bg}

if __name__=="__main__":
    bundle={}
    for key,(a,b,e,m) in TEMPLATES.items():
        with ThreadPoolExecutor(6) as pool:
            rows=list(pool.map(lambda st:analyze_station(st,sec(a),sec(b)),STATIONS))
        good=[x for x in rows if x.get("reference_selected")]
        bg=np.mean([x["_background"] for x in good],axis=0) if good else np.array([])
        score=np.mean([x["fixed_cc"] for x in good]) if good else None
        for x in rows:x.pop("_background",None)
        bundle[key]={"candidate":b,"reference":e,"magnitude_of_reference":m,
                     "stations":rows, "selected_stations":len(good),
                     "mean_fixed_cc":None if score is None else round(float(score),4),
                     "joint_controls_at_least":int(np.sum(bg>=score)) if len(bg) else None,
                     "joint_controls_count":len(bg)}
        print(json.dumps(bundle[key]),flush=True)
    (HERE/"accelerometers.json").write_text(json.dumps(bundle,indent=2)+"\n")
    expected = {"a": .577, "c": .414}
    for key, target in expected.items():
        result = bundle[key]
        if result["selected_stations"] != 2 or abs(result["mean_fixed_cc"] - target) > .003:
            raise SystemExit(f"Archive replay differs from the published check for candidate {key}: {result['mean_fixed_cc']}")
