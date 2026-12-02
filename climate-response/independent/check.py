"""Check finite heating spectra and continuum dual inequalities using rational arithmetic."""
from fractions import Fraction as F
from math import comb, lcm
import json
from pathlib import Path


def rational(value):
    return F(str(value))


def polyeval(coeff, z):
    out = F(0)
    for c in reversed(coeff):
        out = out*z + c
    return out


def basis(j,z):
    return F(j) if z == 1 else (1-z**j)/(1-z)


def positive(coeff, lo, hi):
    """Prove p>=0 on [lo,hi] by exact Bernstein coefficient subdivision."""
    n=len(coeff)-1
    # Transform to [0,1], then convert ascending powers to Bernstein coefficients.
    powers=[(hi-lo)**k*sum(v*comb(j,k)*lo**(j-k) for j,v in enumerate(coeff) if j>=k)
            for k in range(n+1)] if (lo,hi)!=(0,1) else coeff
    bern=[sum(powers[k]*F(comb(j,k),comb(n,k)) for k in range(j+1)) for j in range(n+1)]
    d=lcm(*(v.denominator for v in bern))
    stack=[([int(d*v) for v in bern],0)]
    while stack:
        row,depth=stack.pop()
        if min(row)>=0:
            continue
        if depth>45 or row[0]<0 or row[-1]<0:
            return False
        left=[]; right=[]
        for shift in range(n,-1,-1):
            left.append(row[0]<<shift)
            right.append(row[-1]<<shift)
            row=[x+y for x,y in zip(row,row[1:])]
        stack.extend(((left,depth+1),(right[::-1],depth+1)))
    return True


def exp_negative(q):
    """Rational enclosure of exp(-q) by reciprocal positive Taylor series."""
    v=s=F(1)
    for k in range(1,129):
        v=v*q/k
        s+=v
    err=v*q/129/(1-q/130)
    return 1/(s+err),1/s


def ranges(which):
    if which=='all':
        return F(0),F(1),F(0),F(1)
    assert which=='finite'
    low_lo,low_hi=exp_negative(F(25))
    top_lo,top_hi=exp_negative(F(1,200))
    outer_lo,inner_lo,inner_hi,outer_hi=map(F,['0.00000000001388','0.00000000001389',
                                                '0.995012479192','0.995012479193'])
    assert outer_lo<low_lo<low_hi<inner_lo<inner_hi<top_lo<top_hi<outer_hi
    return outer_lo,outer_hi,inner_lo,inner_hi


def check(row,center,years,which):
    inner = rational(row['intercept'])
    atoms=[(rational(z),rational(w)) for z,w in row['atoms']]
    outer_lo,outer_hi,inner_lo,inner_hi=ranges(which)
    assert all(inner_lo<=z<=inner_hi and w>=0 for z,w in atoms)
    def means(j):
        return inner+sum(w*basis(j,z) for z,w in atoms)
    epsilon=F('0.10')
    assert all(abs(means(j)-y)<=epsilon for j,y in enumerate(center))
    k=years//25-2
    attainable=(means(k)+means(k+1))/2
    c=list(map(rational,row['dual']))
    assert len(c)==len(center)==6 and sum(c)==1
    # If sign=1 we prove a lower bound. Each coefficient in g-kernel
    # comes from one of the two target windows and the six observed ones.
    sign=row['sign']
    assert sign in (-1,1)
    diff=[sign*(F(1 if i<k else 0)+F(1 if i<k+1 else 0))/2
          -sign*sum(c[i+1:]) for i in range(k+1)]
    assert positive(diff,outer_lo,outer_hi)
    bound=sum(a*b for a,b in zip(c,center))-sign*epsilon*sum(map(abs,c))
    assert 0<=sign*(attainable-bound)<F('0.0005'), (float(attainable),float(bound))
    return float(bound),float(attainable)


def main():
    data=json.loads(Path(__file__).with_name('certificates.json').read_text())
    for model,obj in data.items():
        y=list(map(rational,obj['first_six']))
        for cls in ['all','finite']:
            for yr in [600,1000]:
                lo,hi=(check(row,y,yr,cls) for row in obj[cls][str(yr)])
                print(model,cls,yr,'%.6f–%.6f'%(lo[0],hi[0]),
                      'attainable %.6f–%.6f'%(lo[1],hi[1]))


if __name__=='__main__':
    main()
