"""Independent audit of the 16x16 mixed formula; stdlib, exact integer intervals."""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
from math import isqrt,sqrt
from pathlib import Path
import json

from audit import check_tensor, read_source, rebase

SCALE=10**14


def diagonal(terms,scales,rows,cols):
    p,t,s=[list(map(Q,scales[i:i+4])) for i in (0,4,8)]
    assert len(scales)==12 and all(v>0 for v in p+t+s)
    assert sorted(rows)==sorted(cols)==list(range(4))
    return [
        ([a[4*i+j]*t[j]/p[i] for i in rows for j in range(4)],
         [b[4*i+j]*s[j]/t[i] for i in range(4) for j in cols],
         [c[4*i+j]*p[i]/s[j] for i in rows for j in cols])
        for a,b,c in terms]


def component_intervals(term):
    a,b,c=term
    product=sum(x*x for x in a)*sum(x*x for x in b)
    lower=[];upper=[]
    for x in c:
        radicand=x*x*product
        k=isqrt((SCALE**2*radicand.numerator)//radicand.denominator)
        lower.append(k)
        upper.append(k+int(k*k*radicand.denominator!=SCALE**2*radicand.numerator))
    return lower,upper


def main(schedule,base,inputs):
    mixed=json.loads(schedule.read_bytes())
    spec=json.loads(base.read_bytes())
    leaf=list(rebase(read_source(inputs),spec['S'],spec['R']))
    raw=(inputs/'chen.json').read_bytes()
    assert sha256(raw).hexdigest()=='dca0c00e4c00c0cb6a988938b06c81bde03a17320dd8a0a6751fe95748dbc4f4'
    chen=json.loads(raw)
    old=Q(chen['meta']['row_scale']); h=Q(mixed['h'])
    rename={k*f(old):k*f(h) for k in [1,-1,Q(1,2),-Q(1,2)] for f in [lambda x:x, lambda x:1/x]}
    original=[[[Q(x) for row in v for x in row] for v in term] for term in zip(chen['u'],chen['v'],chen['w'])]
    constants={Q(0),Q(1),Q(-1),Q(1,2),-Q(1,2),Q(1,4),-Q(1,4),Q(2),Q(-2)}
    assert all(x in rename or x in constants for term in original for row in term for x in row)
    specialized=[[[rename.get(v,v) for v in row] for row in term] for term in original]
    natural=range(4)
    root=diagonal(specialized,mixed['diagonal_scales'],natural,natural)
    check_tensor(root)
    lows=[[0]*16 for _ in range(16)]
    highs=[[0]*16 for _ in range(16)]
    assert len(root)==len(mixed['inner_permutations'])==len(mixed['child_diagonal_scales'])==48
    for term,perm,scales in zip(root,mixed['inner_permutations'],mixed['child_diagonal_scales']):
        child=diagonal(leaf,scales,*perm)
        check_tensor(child)
        alo,ahi=component_intervals(term)
        childweights=[component_intervals(t) for t in child]
        blo,bhi=([sum(v[t][j] for v in childweights) for j in range(16)] for t in (0,1))
        for i in range(16):
            for j in range(16):
                lows[i][j]+=alo[i]*blo[j]
                highs[i][j]+=ahi[i]*bhi[j]
    l=max(map(max,lows));r=max(map(max,highs));den=SCALE*SCALE
    assert Q(43488,100)<Q(l,den)<=Q(r,den)<Q(43489,100)
    print("Verified 49 x 4,096 exact coefficient equations and 256 intervals.")
    print("Maximum lies in",l,"/",den,"through",r,"/",den)
    print("Per-level effective value:",sqrt(float(Q(r,den))))


if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run without -O")
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('mixed_schedule','base_schedule'):p.add_argument(name,type=Path)
    p.add_argument('input_directory',type=Path,nargs='?')
    a=p.parse_args()
    if a.input_directory is None:
        import sys
        sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
        from fetch import CACHE, fetch
        fetch()
        a.input_directory = CACHE
    main(a.mixed_schedule,a.base_schedule,a.input_directory)
