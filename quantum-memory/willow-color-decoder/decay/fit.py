"""Fit logical fidelity versus cycles and bootstrap the paired change.

Usage: python fit.py heldout.json
Only the released per-condition totals from the primary comparison are needed.
"""
import argparse
import json
from pathlib import Path
import numpy as np

ROUNDS = np.arange(6, 51, 4)


def fit(y, n, *, log_fit=True, weights=True, cycles=ROUNDS):
    """Batch fits to F(r)=A exp(k r) with free amplitude; return eps, fit SE."""
    var = (1 - y*y) / n
    w = 1 / var if weights else np.ones_like(var)
    z = np.log(y)
    if log_fit:
        obs, w = z, (w*y*y if weights else w)
    meanx = np.sum(w*cycles, axis=-1) / np.sum(w,axis=-1)
    meany = np.sum(w*z,axis=-1) / np.sum(w,axis=-1)
    centered = cycles - meanx[...,None]
    k = np.sum(w*centered*z,axis=-1) / np.sum(w*centered**2,axis=-1)
    a = meany-k*meanx
    if log_fit:
        residual = obs-a[...,None]-k[...,None]*cycles
        deriv_weight = w
    else:
        for _ in range(6):
            predicted = np.exp(a[...,None] + k[...,None]*cycles)
            u = w*predicted**2
            d = (y-predicted)/predicted
            xt = np.sum(u*cycles, axis=-1)/np.sum(u, axis=-1)
            ct = cycles-xt[...,None]
            dk = np.sum(u*ct*d, axis=-1) / np.sum(u*ct**2,axis=-1)
            a += np.sum(u*d,axis=-1)/np.sum(u,axis=-1)-dk*xt
            k += dk
        predicted = np.exp(a[...,None]+k[...,None]*cycles)
        residual,deriv_weight=y-predicted,w*predicted**2
    x_mean = np.sum(deriv_weight*cycles,axis=-1)/np.sum(deriv_weight,axis=-1)
    variance_k = (np.sum(w*residual**2,axis=-1)/(len(cycles)-2)
                  / np.sum(deriv_weight*(cycles-x_mean[...,None])**2,axis=-1))
    return -.5*np.expm1(k), .5*np.exp(k)*np.sqrt(variance_k)


def analyse(path, repeats):
    rows = sorted(json.loads(Path(path).read_text())["runs"],key=lambda r:r["run"])
    assert [r["run"] for r in rows]==[f"{b}/r{k:03d}" for b in "XZ" for k in ROUNDS]
    n=rows[0]["shots"]
    assert all(r["shots"]==n for r in rows)
    ncell=[]
    for row in rows:
        base=row["calibrated"]
        own=row["primary"]["errors"]
        rescue=row["primary"]["rescues"]
        regression=row["primary"]["regressions"]
        both_wrong=base-rescue
        assert own==both_wrong+regression
        ncell.append((n-both_wrong-rescue-regression,rescue,regression,both_wrong))
    cell=np.array(ncell).reshape(2,12,4)
    freq = 1-2*(cell[...,1]+cell[...,3])/n
    new = 1-2*(cell[...,2]+cell[...,3])/n
    def slopes(y):
        return [float(v*100) for v in fit(y.mean(axis=0),2*n)]
    print("Pooled weighted log-fidelity fit, % per cycle [estimate, residual-scaled SE]:")
    print("Released",slopes(freq),"combined",slopes(new))
    print("Individual X/Z fits (%):",fit(freq,n)[0]*100,fit(new,n)[0]*100)
    print("Differences (combined minus released; percentage points):")
    print("Pooled weighted nonlinear",100*(fit(new.mean(0),2*n,log_fit=False)[0]-fit(freq.mean(0),2*n,log_fit=False)[0]))
    print("Pooled unweighted nonlinear",100*(fit(new.mean(0),2*n,weights=False,log_fit=False)[0]-fit(freq.mean(0),2*n,weights=False,log_fit=False)[0]))
    print("Excluded first duration",100*(fit(new.mean(0)[1:],2*n,cycles=ROUNDS[1:])[0]-fit(freq.mean(0)[1:],2*n,cycles=ROUNDS[1:])[0]))
    rng=np.random.default_rng(138853)
    delta=[]
    for start in range(0,repeats,1000):
        b=min(repeats-start,1000)
        paired=rng.multinomial(n,cell/n,size=(b,2,12))
        old=1-2*(paired[...,1]+paired[...,3])/n
        updated=1-2*(paired[...,2]+paired[...,3])/n
        delta.extend(100*(fit(updated.mean(1),2*n)[0]-fit(old.mean(1),2*n)[0]))
    quantiles=np.quantile(delta,[.025,.5,.975])
    print("Run-stratified paired percentile interval and median, percentage points:",quantiles)
    assert abs(slopes(freq)[0]-.819)<.0005 and abs(slopes(freq)[1]-.014)<.0005
    assert abs(slopes(new)[0]-.81667)<.00001
    if repeats>=10000: assert quantiles[0]<0<quantiles[-1]

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("heldout",type=Path)
    p.add_argument("--repeats",type=int,default=50000)
    a=p.parse_args()
    analyse(a.heldout,a.repeats)
