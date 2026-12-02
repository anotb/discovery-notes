"""Check the published adversarial mixture via tangents and secants on each subinterval."""
import json
from pathlib import Path
import sys

from flint import arb, ctx


def check(path, pieces=96):
    ctx.prec=128
    d=json.loads(path.read_text())
    n, power, cut=d["N"],d["power"],d["cut"]
    assert n>0 and power>=1 and 0<=cut<=n and pieces>0
    edges=[arb(j**power)/n**power for j in range(n+1)]
    widths=[b-a for a,b in zip(edges,edges[1:])]
    rates=[arb(a)/d["rate_units"] for a in d["rates"]]
    masses=[arb(a)/d["weight_units"] for a in d["weights"]]
    assert len(masses)==len(rates)==n+1
    assert all(m>=0 for m in masses)
    c=1-arb(2).log()
    assert all(r>arb(2).log() for r in rates[cut:])
    # Amplitude at the left boundary of a uniform source or at the endpoint atom.
    amplitudes=[]
    for j,(r,m) in enumerate(zip(rates,masses)):
        if j<cut:
            amplitudes.append(m/widths[j])
        elif j==n:
            amplitudes.append(m*(r+c)**2/r)
        else:
            factor=m*(1+c/r)**2/widths[j]
            amplitudes.append(factor*(-(-r*widths[j]).expm1()))
    reciprocal=arb(0)
    for k,width in enumerate(widths):
        h=width/pieces
        # Contributions from future intervals are sums of convex exponentials.
        # Their midpoint tangents form an affine lower bound everywhere.
        tangent_left=[arb(0) for _ in range(pieces)]
        tangent_right=[arb(0) for _ in range(pieces)]
        for j in range(max(cut,k+1),n+1):
            r=rates[j]
            value=amplitudes[j]*(-r*(edges[j]-edges[k]-h/2)).exp()
            step=(r*h).exp()
            for i in range(pieces):
                tangent_left[i]+=value*(1-r*h/2)
                tangent_right[i]+=value*(1+r*h/2)
                value*=step
        # The current uniform source is concave on its own interval; use
        # its exact chord. Infinite-rate sources instead contribute constants.
        if k<cut:
            active=[amplitudes[k]]*(pieces+1)
        else:
            r=rates[k]
            factor=masses[k]*(1+c/r)**2/width
            active=[factor*(-(-r*h*(pieces-i)).expm1()) for i in range(pieces+1)]
        for i in range(pieces):
            a=tangent_left[i]+active[i]
            b=tangent_right[i]+active[i+1]
            assert a>0 and b>0
            # The chord of the reciprocal of a positive affine function
            # upper bounds that reciprocal.
            reciprocal+=h*(1/a+1/b)/2
    result=1/(sum(masses)*reciprocal)
    assert result>arb("1.10305935")
    return result


if __name__=="__main__":
    path=(Path(sys.argv[1]) if len(sys.argv)>1 else
          Path(__file__).resolve().parents[1]/"lower"/"witness.json")
    print("Any unit-charge input has ratio at least",check(path))
