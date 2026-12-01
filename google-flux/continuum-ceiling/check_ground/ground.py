"""An all-time probability ceiling with rational certificates and a variational spectral-gap bound."""
from fractions import Fraction as Q
from math import ceil, isqrt
from pathlib import Path
import json


def geometry():
    edges = [(x*3+y,(x+1)*3+y) for x in range(3) for y in range(3)]
    edges += [(x*3+y,x*3+y+1) for x in range(4) for y in range(2)]
    faces=[]
    for x in range(3):
        for y in range(2):
            corners={x*3+y,x*3+y+1,(x+1)*3+y,(x+1)*3+y+1}
            faces.append(sum(1<<i for i,(a,b) in enumerate(edges) if a in corners and b in corners))
    words=[0]
    for face in faces:
        words += [w^face for w in words]
    assert len(set(words))==64 and len(edges)==17
    event=[]
    for w in words:
        reach={1}
        for _ in range(11):
            for i,(a,b) in enumerate(edges):
                if w>>i&1 and (a in reach or b in reach):
                    reach.update((a,b))
        event.append(10 in reach)
    lengths=[w.bit_count() for w in words]
    assert sorted(lengths)[1]==4 and event.count(True)==27
    return lengths,event


def sqrt_upper(x, scale=10**22):
    assert x>=0
    lower=isqrt((x.numerator*scale**2)//x.denominator)
    result=Q(lower+1,scale)
    assert result*result>=x
    return result


def evaluate(v,radius,r0):
    lengths,ev=geometry()
    # For the physical H after a global shift: diag(2 h_E length) - sum(face flips).
    hv=[Q(14,5)*lengths[s]*v[s]-sum(v[s^(1<<i)] for i in range(6)) for s in range(64)]
    norm=sum(a*a for a in v)
    energy=sum(a*b for a,b in zip(v,hv))/norm
    residual2=sum((b-energy*a)**2 for a,b in zip(v,hv))/norm
    # Weyl: the second eigenvalue is at least 4*(14/5)-6 = 26/5.
    # Vacuum trial energy zero puts the lowest eigenvalue at or below zero.
    assert energy<0
    eps=sqrt_upper(residual2)/(Q(26,5)-energy)
    pe=Q(sum(a*a for a,b in zip(v,ev) if b),norm)
    psi=[r0**i.bit_count()/(1+r0**2)**3 for i in range(64)]
    assert sum(x*x for x in psi)==1
    overlap2=sum(a*b for a,b in zip(v,psi))**2/norm
    # Ground and orthogonal norms are invariant under exact continuous evolution.
    # The product input varies with ||d psi/dr||=sqrt(6)/(1+r^2).
    amplitude=sqrt_upper(pe)+sqrt_upper(1-overlap2)+(1+sqrt_upper(Q(2)))*eps+sqrt_upper(Q(6))*radius
    return {"r_center":str(r0),"r_radius":str(radius),"rayleigh":float(energy),
            "trial_sin_angle_bound":float(eps),"reference_infidelity":float(1-overlap2),
            "trial_event_probability":float(pe),"probability_upper_ppm":ceil(10**9*amplitude**2)/1000}


if __name__=="__main__":
    v=json.loads(Path(__file__).with_name("trial.json").read_bytes())
    assert len(v)==64 and all(type(a) is int for a in v)
    r0=Q(895795,10**7)
    cases=[evaluate(v,Q(1,10**6),r0), evaluate(v,Q(3,10000),Q(895,10000))]
    print(json.dumps(cases,indent=2))
    assert cases[0]["probability_upper_ppm"]<95 and cases[1]["probability_upper_ppm"]<111
