"""Continuous-spectrum bounds on a future block mean from six noisy early blocks."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
Q = 10**10
MODELS = ("all", "finite")


def limits(domain, outer):
    if domain == "all":
        return F(0), F(1)
    # Outward and inward rational endpoints for exp(-25) and exp(-.005).
    from decimal import Decimal as D
    assert D(0) < D(-25).exp().next_minus() < D(-25).exp().next_plus() < D("0.0000000001")
    assert D(".995012479") < D("-.005").exp().next_minus() < D("-.005").exp().next_plus() < D(".995012480")
    return (F(0), F(995012480, 10**9)) if outer else (F(1, Q), F(995012479, 10**9))


def target_coefficients(j):
    # Mean of B_j and B_(j+1) in terms of the spectral increment measure.
    return [Q] * j + [Q // 2]


def design(rate, j):
    import numpy as np
    basis = np.zeros((j+2, len(rate)))
    for k in range(1, len(basis)):
        basis[k] = 1 + rate*basis[k-1]
    return basis[:6], (basis[j]+basis[j+1])/2


def gridmax(coeff, lo, hi, n=2048):
    """Upper-bound a rational polynomial on the entire interval, in exact arithmetic."""
    d = len(coeff)-1
    step = (hi-lo)/n
    from math import lcm
    den = lcm(lo.denominator, step.denominator)
    left = int(lo*den)
    stride = int(step*den)
    # Homogenize once so all Horner operations on the grid use integers.
    scaled = [k * den**(d-i) for i,k in enumerate(coeff)]
    best = None
    for x in range(left, left+n*stride+1,stride):
        y = 0
        for c in reversed(scaled):
            y = y*x+c
        if best is None or y>best:
            best = y
    # P >= its chord if P'' <= 0. Bounding -P'' limits the excess over the chord.
    curvature = sum(max(0,-a)*k*(k-1) for k,a in enumerate(coeff))
    return F(best,Q*den**d) + step**2 * F(curvature,8*Q)


def certify(record, y, epsilon, domain, j):
    outer_lo,outer_hi = limits(domain,True)
    inner_lo,inner_hi = limits(domain,False)
    M = y[1]-y[0]+2*epsilon
    if M < 0:
        assert record["kind"]=="decreasing"
        return None
    sign = record["sign"]
    v = record["dual"]
    assert sum(v)==sign*Q
    coeff=[sign*k for k in target_coefficients(j)]
    for k in range(1,6):
        for power in range(k):
            coeff[power]-=v[k]
    err = max(0,gridmax(coeff,outer_lo,outer_hi))
    if sign==0:
        # P = -v·S. Feasibility requires -M*err <= v·B <= v·y+eps |v|_1.
        assert sum((q*t+epsilon*abs(q))/Q for t,q in zip(y,v)) + M*err < 0
        return None
    upper = sum((q*t+epsilon*abs(q))/Q for t,q in zip(y,v)) + M*err
    primal=record["primal"]
    a=F(primal["intercept"],Q)
    blocks=[a for _ in range(j+2)]
    for num,den,weight in primal["atoms"]:
        z,m=F(num,den),F(weight,Q)
        assert inner_lo <= z <= inner_hi and m>0
        s=F(0)
        for k in range(1,len(blocks)):
            s=1+z*s
            blocks[k]+=m*s
    assert all(abs(b-observed)<=epsilon for b,observed in zip(blocks,y))
    attained=sign*(blocks[j]+blocks[j+1])/2
    assert attained <= upper
    return attained,upper


def build(y,epsilon,domain,j):
    import numpy as np
    from scipy.optimize import linprog
    lo,hi=limits(domain,False)
    n=2048
    grid=np.linspace(float(lo),float(hi),n+1)
    S,target=design(grid,j)
    G=np.column_stack((np.ones(6),S))
    A=np.vstack((G,-G))
    obs=np.asarray(y,dtype=float)
    bounds=[(None,None)]+[(0,None)]*len(grid)
    if y[1]-y[0]+2*epsilon<0:
        return [{"kind":"decreasing"}]
    def multipliers(result,sign):
        m=result.ineqlin.marginals
        v=[int(round(t*Q)) for t in m[6:]-m[:6]]
        v[0]=sign*Q-sum(v[1:])
        return v
    items=[]
    for sign in (1,-1):
        result=linprog(-sign*np.r_[1,target],A_ub=A,
                       b_ub=np.r_[obs,-obs]+float(epsilon)-1e-7,bounds=bounds,
                       method="highs-ds")
        if not result.success:
            soft=linprog(np.r_[np.zeros(len(grid)+1),1],
                         A_ub=np.column_stack((A,-np.ones(12))),b_ub=np.r_[obs,-obs],
                         bounds=bounds+[(0,None)],method="highs-ds")
            assert soft.success
            return [{"kind":"infeasible","sign":0,"dual":multipliers(soft,0)}]
        atoms=[]
        for idx,w in enumerate(result.x[1:]):
            if round(w*Q)>0:
                z=lo+(hi-lo)*F(idx,n)
                atoms.append([z.numerator,z.denominator,round(w*Q)])
        items.append(dict(kind="feasible",sign=sign,dual=multipliers(result,sign),
                          primal=dict(intercept=round(result.x[0]*Q),atoms=atoms)))
    return items


def evaluate(inputs,rows):
    results=[]
    for row in rows:
        name,ep,domain,j=row["model"],row["epsilon"],row["domain"],row["j"]
        y=[F(v,10000) for v in inputs[name]]
        checked=[certify(r,y,F(ep,100),domain,j) for r in row["ends"]]
        entry=dict(model=name,epsilon=ep/100,domain=domain,j=j)
        if checked[0] is not None:
            (max_feas,max_upper),(negmin_feas,negmin_upper)=checked
            from math import floor,ceil
            # Decimal displays point outward on both extremum brackets.
            def bracket(a,b):return [floor(a*10**6)/10**6,ceil(b*10**6)/10**6]
            entry.update(low=bracket(-negmin_upper,-negmin_feas),high=bracket(max_feas,max_upper))
            assert max(max_upper-max_feas,negmin_upper-negmin_feas)<F(15,1000)
        results.append(entry)
    return results


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build",action="store_true")
    args=parser.parse_args()
    path=HERE/"spectra.json"
    if args.build:
        import numpy as np
        from source.longrun_source import annual_anomalies
        inputs={k:[int(round(float(block.mean(dtype=np.float64))*10000)) for block in v.reshape(6,25)]
                for k,v in sorted(annual_anomalies(end_year=150).items())}
        assert len(inputs)==10
        rows=[]
        for name,early in inputs.items():
            y=[F(v,10000) for v in early]
            for domain in MODELS:
                for ep in ([5,10,20] if domain=="all" else [10]):
                    for j in (22,38):
                        rows.append(dict(model=name,epsilon=ep,domain=domain,j=j,ends=build(y,F(ep,100),domain,j)))
        data=dict(first_six=inputs,ranges=rows)
        path.write_text(json.dumps(data,separators=(",",":"))+"\n",encoding="utf-8")
    data=json.loads(path.read_bytes())
    results=evaluate(data["first_six"],data["ranges"])
    if args.build:
        (HERE/"early-bounds.json").write_text(json.dumps(results,indent=2)+"\n",encoding="utf-8")
    else:
        assert results==json.loads((HERE/"early-bounds.json").read_bytes())
    for row in results:
        if row["epsilon"]==.1 and row["domain"]=="all" and row["j"]==38:
            print(row["model"],row.get("low"),row.get("high"))


if __name__=="__main__":
    main()
