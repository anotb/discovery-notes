"""Fit candidate spectra and dual weights. Exact verification is in check.py."""
from pathlib import Path
import sys
import json
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, vstack
from fractions import Fraction as F
from check import ranges, check, positive

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'source'))
from longrun_source import annual_anomalies


def features(z,yrs):
    k=yrs//25-2
    ss=np.vstack((np.zeros(len(z)),np.cumsum(z[None,:]**np.arange(k+1)[:,None],axis=0)))
    return ss[:6],(ss[k]+ss[k+1])/2


def rounded(x,n=11):
    return F(f'{x:.{n}f}')


def solve(z,y,yrs,sign,tight):
    h,g=features(z,yrs)
    d=np.column_stack((np.ones(6),h))
    a=csr_matrix(d)
    epsilon=0.10-(1e-7 if tight else 0)
    fit=linprog(sign*np.r_[1,g],A_ub=vstack((a,-a)),b_ub=np.r_[y+epsilon,-y+epsilon],
                bounds=[(None,None)]+[(0,None)]*len(z),method='highs-ds',
                options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
    assert fit.success,fit.message
    return fit


def generate(y,yrs,sign,cls):
    left,right,inner_lo,inner_hi=ranges(cls)
    lo,hi=float(inner_lo),float(inner_hi)
    z=np.linspace(lo,hi,1025)
    for step in [1/1024,1/16384,1/262144]:
        fit=solve(z,y,yrs,sign,False)
        support=z[fit.x[1:]>1e-10]
        nearby=support[:,None]+step*np.linspace(-1,1,33)
        z=np.unique(np.clip(np.r_[z,nearby.ravel()],lo,hi))
    fit=solve(z,y,yrs,sign,False)
    tight=solve(z,y,yrs,sign,True)
    mult=fit.ineqlin.marginals
    coeff=[rounded(c,9) for c in sign*(mult[:6]-mult[6:])]
    coeff[0]=1-sum(coeff[1:])
    atoms=[]
    for zz,ww in zip(z,tight.x[1:]):
        if ww>0:
            zz=min(inner_hi,max(inner_lo,rounded(zz,13)))
            w=rounded(ww)
            if w: atoms.append([str(zz),str(w)])
    for slack in [F(1,10**k) for k in range(8,3,-1)]:
        cc=coeff.copy();cc[0]+=sign*slack;cc[1]-=sign*slack
        row=dict(sign=sign,intercept=str(rounded(tight.x[0])),atoms=atoms,dual=list(map(str,cc)))
        try:
            check(row,[rounded(t,4) for t in y],yrs,cls)
        except AssertionError:
            continue
        return row
    raise RuntimeError('Failed to enclose',yrs,sign,cls,y)


def main():
    data={}
    for model,temp in annual_anomalies(1,150).items():
        y=np.array([round(float(v),4) for v in temp.reshape(6,25).mean(1)])
        item=dict(first_six=list(map(str,y)))
        for cls in ('all','finite'):
            item[cls]={}
            for year in [600,1000]:
                item[cls][str(year)]=[generate(y,year,s,cls) for s in [1,-1]]
        data[model]=item
        print(model,'done',flush=True)
    (ROOT/'certificates.json').write_text(json.dumps(data,indent=1)+'\n')


if __name__=='__main__': main()
