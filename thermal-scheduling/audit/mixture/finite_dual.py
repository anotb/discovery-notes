"""Finite thermal networks: integrate independent affine bounds on each dual kernel."""
from fractions import Fraction
import json
from pathlib import Path
import sys

from flint import arb,ctx

ctx.prec=124
LOG2=arb(2).log()


def exact(x):
    f=Fraction(x)
    return arb(f.numerator)/f.denominator


def absorb(x):
    return -(-x).expm1()


def one_pole_inverse(r):
    assert r>LOG2
    return (r+1-LOG2)**2/r


def mixed_inverse(k,fast):
    # For cap 1 on p+k*integral(p), choose p=P until a, then
    # p=P*exp(-k*(t-a)). P=1/(1+k*a), a=max(0,1-2ln(2)/k).
    # The product kernel at finite rates gives for this comparator
    # F*(exp(-F*.)*p) <= F/(F-k)*p and exp(-e*.)*p <= integral(p).
    assert k>0 and fast>k
    if k>2*LOG2:
        start=1-2*LOG2/k
    else:
        assert k<2*LOG2
        start=arb(0)
    p0=1/(1+k*start)
    Q=p0.sqrt()*(start+2*absorb(k*(1-start)/2)/k)
    return Q**2*(1-k/fast)


def line_bounds(left,right,r,h,constant,amplitude):
    # f(s)=constant+amplitude*exp(-r*(b-s)). A positive exponential
    # lies above its left tangent; a negative one lies above its chord.
    # Sum the endpoint values of these affine minorants for every cell.
    step=(-r*h).exp()
    pos=(amplitude+abs(amplitude))/2
    neg=amplitude-pos
    for i in reversed(range(len(left))):
        oldneg=neg
        pos*=step
        neg*=step
        left[i]+=constant+pos+neg
        right[i]+=constant+pos*(1+r*h)+oldneg


def enclose(path,fast=100_000_000,slow=Fraction(1,1_000_000),pieces=40,
            cap_scalar=False):
    fast,slow=exact(fast),exact(slow)
    assert fast>LOG2 and slow>0 and pieces>0
    d=json.loads(path.read_text())
    src=d['sources']; n=len(src)
    assert n==d['n']>0 and d['power']>=1
    edges=[exact(Fraction(i,n)**d['power']) for i in range(n+1)]
    widths=[b-a for a,b in zip(edges,edges[1:])]
    fast_levels=[]; slow_levels=[]; single=[]; total=arb(0)
    for j,(kind,code,units) in enumerate(src):
        r=arb(code)/d['rate_units']
        m=arb(units)/d['weight_units']
        assert m>=0 and r>0
        total+=m
        f=e=arb(0)
        if kind=='inf' or (kind=='s' and cap_scalar and r>fast):
            f=m*one_pole_inverse(fast)/(fast*widths[j])
        elif kind=='m':
            factor=m*mixed_inverse(r,fast)/widths[j]
            f=factor
            e=factor*r/slow
        else:
            assert kind in ('s','atom')
            term=m*one_pole_inverse(r)
            if kind=='atom':
                single.append((j,r,arb(0),term))
            else:
                term/=r*widths[j]
                single.append((j,r,term,-term))
        fast_levels.append(f)
        slow_levels.append(e)

    # A finite F-only atom at every downward jump supplies exactly the
    # needed coefficient jump. Its heat per unit measure is 1/H(F).
    atoms=[]
    for a,b in zip(fast_levels,fast_levels[1:]+[arb(0)]):
        delta=a-b
        amp=(delta+abs(delta))/2
        atoms.append(amp)
        total+=amp/one_pole_inverse(fast)
    # Traverse from t=1 backwards to propagate the exact fast and slow
    # exponential kernels, including left overlap from *every* source.
    fast_next=slow_next=arb(0)
    inverse=arb(0)
    for k in reversed(range(n)):
        width=widths[k]
        h=width/pieces
        left=[arb(0) for _ in range(pieces)]
        right=[arb(0) for _ in range(pieces)]
        ff,ss=fast_levels[k],slow_levels[k]
        fa=fast_next+atoms[k]-ff
        sa=slow_next-ss
        line_bounds(left,right,fast,h,ff,fa)
        line_bounds(left,right,slow,h,ss,sa)
        fast_next=ff+fa*(-fast*width).exp()
        slow_next=ss+sa*(-slow*width).exp()
        for j,r,constant,amplitude in single:
            if k>j:
                continue
            if k==j:
                line_bounds(left,right,r,h,constant,amplitude)
            else:
                at_left=constant+amplitude*(-r*widths[j]).exp()
                end=at_left*(-r*(edges[j]-edges[k+1])).exp()
                line_bounds(left,right,r,h,arb(0),end)
        for a,b in zip(left,right):
            assert a>0 and b>0
            inverse+=h*(1/a+1/b)/2
    return 1/(total*inverse)


if __name__=='__main__':
    if len(sys.argv)>1:
        path=Path(sys.argv[1])
    else:
        path=Path(__file__).resolve().parents[2]/'mixture'/'witness.json'
    for fast,denom,cap,floor in ((100_000_000,1_000_000,False,'1.1120912'),
                                  (500,100,True,'1.1070725'),
                                  (1000,50,True,'1.1079943')):
        lb=enclose(path,fast,Fraction(1,denom),cap_scalar=cap)
        print(f'F={fast}; slow rate 1/{denom}; lower {lb}')
        assert lb>arb(floor)
