"""Fixed-seed float32 comparisons using a common dense-dot evaluation for the fast formulas."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import json
from pathlib import Path
import numpy as np
from formulas import construction, source, google, chen, fetch

def blocks(X):
    b,n,_=X.shape
    m=n//4
    return X.reshape(b,4,m,4,m).transpose(0,2,4,1,3).reshape(b,m*m,16)

def matrix(X,m):
    b=len(X)
    return X.reshape(b,m,m,4,4).transpose(0,3,1,4,2).reshape(b,4*m,4*m)

def multiply(A,B,levels,switched):
    root,states,first,step=levels
    dtype=np.result_type(A.dtype, root[0].dtype)
    A,B=A.astype(dtype,copy=False),B.astype(dtype,copy=False)
    def rec(A,B,state,top):
        count,n,_=A.shape
        if n==1:return A*B
        m=n//4
        T=root if top else states[state]
        U,V,W=T
        x=(blocks(A)@U.reshape(48,16).T).transpose(0,2,1).reshape(count*48,m,m)
        y=(blocks(B)@V.reshape(48,16).T).transpose(0,2,1).reshape(count*48,m,m)
        if m==1:z=x*y
        elif switched:
            nexts=np.tile(first if top else (state+step)%4,count)
            z=np.empty_like(x)
            for s in range(4):
                ids=np.flatnonzero(nexts==s)
                if ids.size:z[ids]=rec(x[ids],y[ids],s,False)
        else:z=rec(x,y,0,False)
        products=z.reshape(count,48,m*m).transpose(0,2,1)
        return matrix(products@W.reshape(48,16),m)
    return rec(A,B,0,True)

def cast(T):
    return tuple(v.astype(np.complex64 if np.iscomplexobj(v) else np.float32) for v in T)

def main():
    fetch()
    root,states,first,step=construction()
    variants={}
    for key,T in (("AlphaEvolve",google()),("DPS26",source("accurate")),("Chen26",chen()),("balanced_stationary",root)):
        T=cast(T)
        variants[key]=((T,[T],first,step),False)
    variants["four_state"]=((cast(root),[cast(t) for t in states],first,step),True)
    rng=np.random.default_rng(20261202)
    results=[]
    for n, count in [(16,128),(64,32)]:
        for case in ("Gaussian","complex Gaussian","inner-scaled"):
            a=rng.normal(size=(count,n,n)).astype(np.float32)
            b=rng.normal(size=(count,n,n)).astype(np.float32)
            if case=="complex Gaussian":
                a=a+1j*rng.normal(size=a.shape).astype(np.float32)
                b=b+1j*rng.normal(size=b.shape).astype(np.float32)
            elif case=="inner-scaled":
                weights=np.exp2(np.linspace(-8,8,n).round()).astype(np.float32)
                a*=weights[None,None,:];b/=weights[None,:,None]
            high=np.complex128 if np.iscomplexobj(a) else np.float64
            answer=a.astype(high)@b.astype(high)
            denom=np.linalg.norm(a.astype(high),axis=(1,2))*np.linalg.norm(b.astype(high),axis=(1,2))
            errors={}
            for key in [*variants,'classical']:
                if key=='classical':result=a@b
                else:
                    levels,switch=variants[key]
                    # Bound temporary memory independently of the matrix batch size.
                    result=np.concatenate([multiply(a[i:i+4],b[i:i+4],levels,switch)
                                           for i in range(0,count,4)])
                errors[key]=np.max(np.abs(result-answer),axis=(1,2))/denom
            item={"n":n,"distribution":case,"trials":count,
                  "median_normalized_error":{k:float(np.median(v)) for k,v in errors.items()},
                  "four_state_wins":{k:int(np.sum(errors["four_state"]<v)) for k,v in errors.items() if k!="four_state"}}
            results.append(item);print(item,flush=True)
    dest=Path(__file__).with_name('float32-results.json')
    dest.write_text(json.dumps(results,indent=2)+'\n')
if __name__=='__main__':main()
