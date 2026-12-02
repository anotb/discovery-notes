"""Exact rational check of a fixed 16x16 mixed formula with 2,304 products."""
import argparse
from fractions import Fraction as F
from math import isqrt
import json
from pathlib import Path
import sys
import numpy as np
HERE=Path(__file__).resolve().parent


def main():
    if not __debug__:
        raise RuntimeError('Run Python without -O so every certificate assertion is checked.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-dir',type=Path,default=HERE.parent)
    args=parser.parse_args()
    sys.path.insert(0,str(args.source_dir.resolve()))
    from formulas import CACHE, fetch, construction
    from check import identity
    fetch()
    obj=json.loads((CACHE/'chen.json').read_text())
    schedule=json.loads((HERE/'mixed-16.json').read_text())
    h=F(schedule['h'])
    prior=F(obj['meta']['row_scale'])

    def entry(x):
        x=F(x)
        if x.denominator <= 4:
            return x
        # The pinned coefficient table uses only these multiples of h and 1/h.
        for exponent in (-1,1):
            ratio=x/prior**exponent
            if ratio in (F(1),-F(1),F(1,2),-F(1,2)):
                return ratio*h**exponent
        raise ValueError(x)

    U,V,W=[np.vectorize(entry,otypes=[object])(np.array(obj[k],object)) for k in 'uvw']
    p,t,s=np.array([F(x) for x in schedule['diagonal_scales']],object).reshape(3,4)
    U=U*t[None,None,:]/p[None,:,None]
    V=V*s[None,None,:]/t[None,:,None]
    W=W*p[None,:,None]/s[None,None,:]
    tensor=np.zeros((16,16,16),dtype=object)
    for a,b,c in zip(U.reshape(-1,16),V.reshape(-1,16),W.reshape(-1,16)):
        for i in np.flatnonzero(a):
            for j in np.flatnonzero(b):
                for k in np.flatnonzero(c):
                    tensor[i,j,k] += a[i]*b[j]*c[k]
    expected=np.zeros(tensor.shape,dtype=int)
    for i in range(4):
        for j in range(4):
            for k in range(4):
                expected[4*i+j,4*j+k,4*i+k]=1
    assert np.array_equal(tensor,expected)
    leaf=construction()[1][0]
    identity(leaf)
    bits=64; scale=1<<bits
    def bound(a,b,c):
        ns=(a*a).sum()*(b*b).sum()
        floor=isqrt((ns.numerator<<(2*bits))//ns.denominator)
        return F(floor,scale)*abs(c).ravel(),F(floor+1,scale)*abs(c).ravel()
    leaf_u,leaf_v,leaf_w=(np.vectorize(F,otypes=[object])(v) for v in leaf)
    lo=np.full((16,16),F(0),dtype=object);hi=lo.copy()
    for a,b,c,(rr,cc),scal in zip(U,V,W,schedule['inner_permutations'],schedule['child_diagonal_scales'],strict=True):
        assert sorted(rr)==sorted(cc)==list(range(4))
        p,t,s=np.array([F(x) for x in scal],object).reshape(3,4)
        assert min(*p,*t,*s)>0
        # Input/output inverse factors cancel through the inner matrix product.
        us=(leaf_u*t[None,None,:]/p[None,:,None])[:,rr,:]
        vs=(leaf_v*s[None,None,:]/t[None,:,None])[:,:,cc]
        ws=(leaf_w*p[None,:,None]/s[None,None,:])[:,rr,:][:,:,cc]
        childlo,childhi=[sum(entries) for entries in zip(*(bound(x,y,z) for x,y,z in zip(us,vs,ws)))]
        low,high=bound(a,b,c)
        lo+=low[:,None]*childlo;hi+=high[:,None]*childhi
    assert F(43488,100)<lo.max()<=hi.max()<F(43489,100)
    print('Exact root identity and all child permutations verified.')
    print('434.88 < gamma(depth 2) < 434.89. 2,304 products.')
    print(float(lo.max()),float(hi.max()))
if __name__=='__main__':main()
