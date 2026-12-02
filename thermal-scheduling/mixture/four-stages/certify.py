"""Spectral slices and their two-point extremizers. Integer upper certificate."""
from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR, getcontext
import argparse
import json
from pathlib import Path
import numpy as np

getcontext().prec=65
S=10**7
P=10**6

def floor(x):
    return int(x.to_integral_value(rounding=ROUND_FLOOR))
def ceil(x):
    return int(x.to_integral_value(rounding=ROUND_CEILING))
def lo(x):
    return max(0,floor((x*S).next_minus()))
def hi(x):
    return ceil((x*S).next_plus())
def up(n,d):
    return (n+d-1)//d
def decay(x,h):
    if x is None:return D(0),D(0)
    v=(-x*h).exp()
    return max(D(0),v.next_minus()),min(D(1),v.next_plus())
def mass(x,h):
    if x is None:return D(1),D(1)
    if not x:return h,h
    a,b=decay(x,h);A,B=decay(x,D(1))
    return ((1-b).next_minus()/(1-A).next_plus()).next_minus(),((1-a).next_plus()/(1-B).next_minus()).next_plus()
def phi(x):
    a,b=decay(x,D('.5'))
    return (1/(1+b).next_plus()).next_minus(),(1/(1+a).next_minus()).next_plus()
def start(x):
    if not x:return D(1)
    a,b=decay(x,D(1))
    return (x/(1-a).next_plus()).next_minus()
def bounds(values,stage,subtime):
    assert subtime&(subtime-1)==0
    rates=[D(0),D('0.03125')]
    while rates[-1]<subtime*20:
        rates.append((rates[-1]*D('1.045')).quantize(D('0.000001')))
    h=D(1)/subtime; jh=D(1)/len(values)
    rows=[]
    for a,b in zip(rates,rates[1:]+[None]):
        response=0
        for j in range(stage):
            # F_lambda(1)-normalized contribution of stage j. Bound the
            # exponential by its slow endpoint and stage mass by its fast end.
            v=mass(b,jh)[1]*decay(a,jh*(stage-j-1))[1]
            response+=up(hi(v)*values[j]**2,1000**2)
        eq = (D(1)/(1-decay(b,D(1))[0]).next_plus()).next_minus()
        rows.append([lo(phi(a)[0]),hi(phi(b)[1]),lo(decay(b,h)[0]),
                     lo(mass(a,h)[0]),lo(start(a)),response,
                     min(S,hi(decay(a,h)[1])),min(1000*S,lo(eq))])
    return np.array(rows,dtype=np.int64).T

def two_points(low_phi,high_phi,z0,z1):
    i,j=np.triu_indices(len(low_phi))
    valid=(high_phi[j]>=z0)&(low_phi[i]<=z1)
    i,j=i[valid],j[valid]
    dhi=high_phi[j]-high_phi[i];dlo=low_phi[j]-low_phi[i]
    l=np.where(dhi>0,(P*(z0-high_phi[i]))//np.maximum(dhi,1),0)
    r=np.where(dlo>0,up(P*(z1-low_phi[i]),np.maximum(dlo,1)),P)
    l=np.clip(l,0,P);r=np.clip(r,0,P)
    ok=l<=r
    return np.tile(i[ok],2),np.tile(j[ok],2),np.r_[l[ok],r[ok]]

def check_stage(values,stage,measures,subtime):
    # The integer limits below keep every vectorized product inside int64.
    assert subtime in (64,128,256,512)
    assert all(800 <= v <= 1200 for v in values)
    lphi,hphi,q,g,initial,gain,qhi,eq=bounds(values,stage,subtime)
    assert int(gain.min())>S//8 and int(gain.max())<3*S
    n=len(measures[0])-1
    assert subtime%n==0
    largest=0
    for j,m in enumerate(measures):
        assert len(m)==9 and all(isinstance(w,int) and w>0 for w in m)
        assert sum(m)<12_000_000
        assert int(initial.max())*m[-1]<2**63
        z0=S//2+j*S//(2*len(measures))
        z1=up(S*(len(measures)+j+1),2*len(measures))
        a,b,p=two_points(lphi,hphi,z0,z1)
        total=sum(m)
        # Before division by the candidate gain, these states use F_lambda(1)
        # normalization. Capping a lower bound preserves its direction.
        cur=np.minimum(50*S,initial*m[-1]//total)
        cols=[]
        for k in range(subtime):
            src=n*m[k*n//subtime]*S//total
            nxt=np.minimum(50*S,(q*cur+g*src)//S)
            # A step is a convex combination of current state and local
            # equilibrium. This form better preserves both terms near infinity.
            equilibr=np.minimum(50*S,src*eq//S)
            keep=np.where(equilibr>cur,qhi,q)
            alt=(keep*cur+(S-keep)*equilibr)//S
            nxt=np.maximum(nxt,alt)
            cols.append(np.minimum(cur,nxt)*S//gain)
            cur=nxt
        cols=np.array(cols,dtype=np.int64).T
        assert cols.min()>0
        for s in range(0,len(p),400):
            batch=slice(s,s+400)
            W=((P-p[batch,None])*cols[a[batch]]+p[batch,None]*cols[b[batch]])//P
            assert W.min()>0
            loss=up(S*S,W).sum(axis=1)
            largest=max(largest,int(loss.max()))
    return D(largest)/(subtime*S)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--subtime',type=int,default=512,choices=(64,128,256,512))
    args=p.parse_args()
    data=json.loads(Path(__file__).with_name('witness.json').read_text())
    stored=data['measures'];values=data['currents_per_1000']
    assert sum(values)==len(values)*1000 and all(a>=b for a,b in zip(values,values[1:]))
    assert len(stored)==len(values)==4
    results=[]
    for stage,w in enumerate(stored,1):
        assert len(w)==64
        result=check_stage(values,stage,w,args.subtime)
        print('stage',stage,'upper',result,flush=True)
        results.append(result)
    print('all mixtures, all times upper',max(results))
    if args.subtime==512: assert max(results)<D('1.234833')
