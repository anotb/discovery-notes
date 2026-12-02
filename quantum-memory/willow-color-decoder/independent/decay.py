"""Exploratory per-cycle sensitivity with paired, run-stratified resampling."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import binomtest


def fit(count, time, n):
    # Binomial likelihood for Pr(incorrect)=.5*(1-exp(alpha+beta*time)).
    # All replicates fit independently, with separate baselines in each basis.
    offset=np.full(count.shape[:-1]+(1,),-.04)
    slope=np.full_like(offset,-.016)
    for _ in range(8):
        contrast=np.exp(offset+slope*time)
        grad=count*contrast/(1-contrast)-(n-count)*contrast/(1+contrast)
        curvature=count*contrast/(1-contrast)**2-(n-count)*contrast/(1+contrast)**2
        one=curvature.sum(axis=-1,keepdims=True)
        two=(curvature*time).sum(axis=-1,keepdims=True)
        three=(curvature*time**2).sum(axis=-1,keepdims=True)
        g=grad.sum(axis=-1,keepdims=True)
        h=(grad*time).sum(axis=-1,keepdims=True)
        det=one*three-two**2
        assert np.all(det>0)
        da=(three*g-two*h)/det
        db=(one*h-two*g)/det
        offset-=da
        slope-=db
    assert np.max(np.abs(da))<1e-10 and np.max(np.abs(db))<1e-10
    return np.squeeze(-np.expm1(slope)/2,axis=-1)


def main(path, replicates):
    rows=json.loads(path.read_text())["runs"]
    assert [r["basis"] for r in rows]==["X"]*12+["Z"]*12
    times=np.array([r["rounds"] for r in rows]).reshape(2,12)
    assert np.array_equal(times[0],times[1])
    counts=np.array([[r["errors"]-r["gain"],r["gain"],r["loss"],
                      r["shots"]-r["errors"]-r["loss"]] for r in rows])
    rng=np.random.default_rng(212548)
    simulations=np.stack([rng.multinomial(10000,ct/10000,size=replicates) for ct in counts],axis=1)
    records=np.concatenate((counts[None,:,:],simulations)).reshape(-1,2,12,4)
    f=fit(records[:,:,:,0]+records[:,:,:,1],times,1e4)
    g=fit(records[:,:,:,0]+records[:,:,:,2],times,1e4)
    gains=(f-g)*100
    interval=np.quantile(gains[1:].mean(axis=1),[.025,.975]).tolist()
    positive=int(np.sum(counts[:,1]>counts[:,2]))
    sign=binomtest(positive,len(rows)).pvalue
    print("Basis-specific per-cycle rates, percent, standard then wrapper",f[0]*100,g[0]*100)
    print("Average slope gain (percentage points) and paired 95% bootstrap interval:",
          gains[0].mean(),interval)
    print("Positive fixed run groups:",positive,"of 24; two-sided sign test",sign)
    assert interval[0]<0<interval[1]


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("data",type=Path,default=Path(__file__).with_name("all-heldout.json"),nargs="?")
    p.add_argument("--bootstrap",type=int,default=20000)
    a=p.parse_args(); main(a.data,a.bootstrap)
