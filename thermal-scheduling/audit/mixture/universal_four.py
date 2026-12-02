"""Independent four-stage certificate with Arb rate intervals and exact vertex weights."""

import argparse
import json
from pathlib import Path

from flint import arb, ctx
import numpy as np

ctx.prec=108
S=2**22


def low(x):
    return int((x*S).lower().floor().unique_fmpz())


def high(x):
    return int((x*S).upper().ceil().unique_fmpz())


def coefficients(rate, h, length):
    if rate is None:
        return arb(1),arb(0),arb(1),None,arb(1),arb(0),arb(1)
    if rate==0:
        return arb(1)/2,arb(1),h,arb(1),None,arb(1),length
    den=-(-rate).expm1()
    return (1/(1+(-rate/2).exp()),(-rate*h).exp(),-(-rate*h).expm1()/den,
            rate/den,1/den,(-rate*length).exp(),-(-rate*length).expm1()/den)


def rate_rows(currents, stage, steps):
    raw=[0,31250]
    # Exact 4%-width intervals, rounded up to micro-rate units.
    while raw[-1]<25*steps*10**6:
        raw.append((104*raw[-1]+99)//100)
    raw=[arb(r)/10**6 for r in raw]+[None]
    tbl=[coefficients(r,arb(1)/steps,arb(1)/len(currents)) for r in raw]
    out=[]
    for l,u in zip(tbl,tbl[1:]):
        response=sum((arb(v)/1000)**2 * u[6] * l[5]**(stage-1-j)
                     for j,v in enumerate(currents[:stage]))
        out.append((max(0,low(l[0])),min(S,high(u[0])),max(0,low(u[1])),
                    min(S,high(l[1])),max(0,low(l[2])),low(l[3]),low(u[4]),high(response)))
    return np.array(out,dtype=np.int64).T


def time_rows(c,j,steps):
    lphi,hphi,emin,emax,gain,initial,equilib,load=c
    total=sum(j)
    assert max(j)>0 and min(j)>=0 and total<12_000_000
    assert int(initial.max())*j[-1]<2**63 and load.min()>S//8
    cap=40*S
    state=np.minimum(cap,initial*j[-1]//total)
    time=[]
    for cell in range(steps):
        density=8*S*j[cell*8//steps]//total
        steady=np.minimum(cap,density*equilib//S)
        blend=np.where(steady<state,emin,emax)
        a=(state*blend+(S-blend)*steady)//S
        b=(state*emin+density*gain)//S
        after=np.minimum(cap,np.maximum(a,b))
        time.append(np.minimum(state,after)*S//load)
        state=after
    return np.array(time).T


def measure_bound(c,weights,slice_index,steps):
    a,b=c[:2]
    t=time_rows(c,weights,steps)
    assert t.min()>0
    # At most two spectral bins support an extreme feasible distribution.
    # For bins i<=j their j-weight must belong to the interval specified by
    # (1-p)*b[i]+p*b[j]>=zlo and (1-p)*a[i]+p*a[j]<=zhi.
    zlo=S*(64+slice_index)//128
    zhi=S*(65+slice_index)//128
    i,j=np.triu_indices(len(a))
    ok=(a[i]<=zhi)&(b[j]>=zlo)
    i,j=i[ok],j[ok]
    lower_num=np.maximum(0,zlo-b[i])
    lower_den=np.maximum(1,b[j]-b[i])
    upper_den=np.maximum(1,a[j]-a[i])
    upper_num=np.where(a[i]==a[j],upper_den,np.minimum(upper_den,zhi-a[i]))
    assert np.all(lower_num<=lower_den) and np.all(upper_num>=0)
    assert np.all(lower_num*upper_den<=upper_num*lower_den)
    best=0
    for numer,denom in ((lower_num,lower_den),(upper_num,upper_den)):
        for start in range(0,len(i),192):
            g=slice(start,start+192)
            n=numer[g,None];d=denom[g,None]
            # t<=cap*S/min(load)<320*S, d<=S+2, and
            # steps*S² < 2^63. Every vectorized product fits int64.
            w=((d-n)*t[i[g]]+n*t[j[g]])//d
            loss=((S*S+w-1)//w).sum(axis=1)
            best=max(best,int(loss.max()))
    return best


def confirm_constant():
    k=arb(1226)/1000; slow=arb(1)/100000; fast=arb(100000)
    charge=2*(-(-k/2).expm1())/k
    endpoint=-(-fast).expm1()-k*(-slow).expm1()/slow
    # For I=exp(-kt/2)/charge, the finite fast convolution is
    # <=F/(F-k)*I(t)^2 and the slow convolution <=integral(I²).
    result=endpoint*charge**2*(1-k/fast)
    assert result > arb("1.244094")
    print("constant-current example:",result,flush=True)


def run(path,stage,steps):
    data=json.loads(path.read_text())
    currents=data['currents_per_1000']
    assert len(currents)==4 and sum(currents)==4000 and min(currents)>=800 and max(currents)<=1200
    assert all(a>=b for a,b in zip(currents,currents[1:]))
    c=rate_rows(currents,stage,steps)
    assert np.all(np.diff(c[0])>=0) and np.all(np.diff(c[1])>=0)
    assert max(c[6])<100*S and np.min(c[6])>=0 and c[2].min()>=0 and c[3].max()<=S
    weights=data['measures'][stage-1]
    assert len(weights)==64 and all(len(j)==9 for j in weights)
    worst=max(measure_bound(c,m,k,steps) for k,m in enumerate(weights))
    result=arb(worst)/(steps*S)
    print(f"stage {stage}, {steps} time cells:",result,flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('witness',type=Path)
    parser.add_argument('--stage',type=int,choices=(1,2,3,4))
    parser.add_argument('--steps',type=int,default=512,choices=(256,512,1024))
    args=parser.parse_args()
    confirm_constant()
    for stage in ([args.stage] if args.stage is not None else range(1,5)):
        result=run(args.witness,stage,args.steps)
        if args.steps==512:
            assert result < arb('1.234222')
