"""Certify a lower bound after arbitrary diagonal rebalancing of the cited comparators."""
import argparse
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import sys
import numpy as np
from flint import arb, fmpq, ctx

HERE=Path(__file__).resolve().parent

def ball(x):
    x=F(x)
    return arb(fmpq(x.numerator,x.denominator))

def norm_squared(x):
    if isinstance(x,(complex,np.complexfloating)):
        return F(float(x.real))**2+F(float(x.imag))**2
    return F(x)**2

def check(table, cert):
    u,v,w=table
    denominator=cert['den']
    assert isinstance(denominator,int) and denominator>0
    weights=iter(cert['n'])
    alpha_total=0
    mass=[[0]*48 for _ in range(3)]
    balances=[[0]*4 for _ in range(3)]
    log_floor=arb(0)
    for typ,coeff in enumerate([w,u,v]):
        for r,i,j in np.argwhere(coeff!=0):
            r,i,j=map(int,(r,i,j))
            n=next(weights)
            assert type(n) is int and n>0
            masses=mass[typ]
            masses[r]+=n
            q=ball(F(n,denominator))
            value=ball(coeff[r,i,j])
            if typ==0:
                alpha_total+=n
                balances[0][i]+=n
                balances[2][j]-=n
                log_floor+=q*(value.log()/2-(16*q).log())
            else:
                if typ==1:
                    balances[0][i]-=n
                    balances[1][j]+=n
                else:
                    balances[1][i]-=n
                    balances[2][j]+=n
                log_floor+=q*(value*ball(F(mass[0][r],n))).log()/2
    assert next(weights,None) is None
    assert alpha_total==denominator and mass[0]==mass[1]==mass[2]
    assert all(n==0 for row in balances for n in row)
    floor=log_floor.exp()
    assert floor>ball(F(21282,1000))
    return floor

def main():
    if not __debug__:
        raise RuntimeError('Run Python without -O so every certificate assertion is checked.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-dir',type=Path,default=HERE.parent)
    args=parser.parse_args()
    sys.path.insert(0,str(args.source_dir.resolve()))
    from formulas import fetch,CACHE,google,source
    ctx.prec=160
    fetch()
    chen=json.loads((CACHE/'chen.json').read_text())
    tables={'Chen':tuple(np.array(chen[k],object) for k in 'uvw'),
            'DPS26':source('accurate'),'AlphaEvolve':google()}
    certs=json.loads(gzip.decompress((HERE/'diagonal-duals.json.gz').read_bytes()))
    for name,t in tables.items():
        u,v,w=(np.vectorize(norm_squared,otypes=[object])(x) for x in t)
        for k,table in enumerate([(u,v,w),(v,w.transpose(0,2,1),u.transpose(0,2,1)),
                                  (w.transpose(0,2,1),u,v.transpose(0,2,1))]):
            print(name,k,check(table,certs[f'{name}-{k}']))
if __name__=='__main__':main()
