"""A separate complex-admittance, interval-LDL lower certificate for the IEEE-57 API case."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import re
from math import isqrt

from flint import acb, acb_mat, arb, ctx, fmpq

HERE = Path(__file__).resolve().parent
INPUT = HERE.parent
NETWORK = INPUT / 'pglib_opf_case57_ieee__api.m'
DUALS = INPUT / 'lower-certificate.json'
ctx.prec=512


def exact(x):
    v=Fraction(str(x))
    return fmpq(v.numerator,v.denominator)


def parse(raw):
    txt='\n'.join(s.split('%')[0] for s in raw.decode().splitlines())
    def table(name):
        body=re.search(r'mpc\.'+name+r'\s*=\s*\[(.*?)\];',txt,re.S).group(1)
        return [[exact(c) for c in row.split()] for row in body.split(';') if row.strip()]
    return exact(re.search(r'mpc\.baseMVA\s*=\s*([^;]*);',txt)[1]),*[table(n) for n in ['bus','gen','branch','gencost']]


def lower_diagonal(A,delta):
    n=A.nrows()
    v=[[A[i,j] for j in range(n)] for i in range(n)]
    for i in range(n):
        v[i][i] += delta
    pivots=[]
    for k in range(n):
        pivot=v[k][k].real
        assert pivot.is_finite() and pivot>0, ('indefinite or interval too wide',k,pivot)
        pivots.append(float(pivot.lower()))
        for j in range(k+1,n):
            mult=v[j][k].conjugate()/pivot
            for i in range(j,n):
                v[i][j]-=v[i][k]*mult
    return min(pivots)


def main():
    raw=NETWORK.read_bytes();base,bb,gg,ll,cc=parse(raw)
    assert sha256(raw).hexdigest()=='cebfab0abc5daff48b1d58cb9026d11d018e389941c9853c1398d464990e0b76'
    du=json.loads(DUALS.read_bytes())
    den=du['denominator']
    assert type(den) is int and den>0
    def multiplier(x):
        assert type(x) is int
        return fmpq(x,den)
    scale=exact(du['objective_scale'])
    n=len(bb);idx={int(b[0]):i for i,b in enumerate(bb)}
    assert (len(idx),len(gg),len(ll),len(cc))==(57,7,80,7)
    assert all(b[12]>0 and b[11]>=b[12] for b in bb)
    assert all(row[7]==1 for row in gg)
    assert all(c[0]==2 and c[3]==3 and c[4]==0 for c in cc)
    allzero=[i for i,b in enumerate(bb) if b[2]==0 and b[3]==0 and
             all(all(g[t]==0 for t in (3,4,8,9)) for g in gg if g[0]==b[0])]
    keep=[i for i in range(n) if i not in allzero]
    assert len(allzero)==15
    Y=acb_mat(n,n);K=acb_mat(n,n);const=fmpq(0)
    lam=[[multiplier(v) for v in pair] for pair in du['balance']]
    # A generic complex multiplier nu on S_i=V_i*conj(y*V)
    # becomes conj(nu)*conj(y_ij) in position (j,i) of the sesquilinear form.
    def add_flow(K,i,j,nu,y):
        K[j,i] += (nu*y).conjugate()
    for i,b in enumerate(bb):
        l,u=[max(fmpq(0),multiplier(x[i])) for x in du['voltage']]
        const += l*b[12]**2-u*b[11]**2
        const -= (lam[i][0]*b[2]+lam[i][1]*b[3])/base
        K[i,i] += u-l
        Y[i,i] += acb(arb(b[4]/base),arb(b[5]/base))
    for g,c in zip(gg,cc):
        a,b=lam[idx[int(g[0])]]
        coeff=c[5]/scale+a/base
        const+=min(coeff*g[8],coeff*g[9])+min(b*g[3],b*g[4])/base+c[6]/scale
    tan=1/arb(3).sqrt()
    for k,line in enumerate(ll):
        i,j=idx[int(line[0])],idx[int(line[1])]
        assert line[10]==1 and line[9]==0 and line[5]>0 and (line[11],line[12])==(-30,30)
        tap=line[8] or fmpq(1)
        assert tap>0
        series=1/acb(arb(line[2]),arb(line[3]))
        charging=acb(0,arb(line[4]/2))
        # Incidence of the actual tap on the from side, plus split end capacitance.
        for side,(s,t,ds,dt) in enumerate(((i,j,1/tap,-1),(j,i,-1,1/tap))):
            ys=(series+charging)*ds**2
            yt=series*ds*dt
            Y[s,s]+=ys
            Y[s,t]+=yt
            x,y=du['thermal'][k][side]
            nu=acb(arb(multiplier(x)),arb(multiplier(y)))
            # Rational ceiling of the Euclidean length gives a valid support plane.
            sq=x*x+y*y
            root=isqrt(sq)
            radius=multiplier(root+int(root*root<sq))
            const-=radius*line[5]/base
            add_flow(K,s,s,nu,ys)
            add_flow(K,s,t,nu,yt)
        lo,hi=[max(multiplier(x),0) for x in du['angle'][k]]
        K[j,i]+=acb(-tan*(lo+hi),arb(lo-hi))
    for i in range(n):
        for j in range(n):
            add_flow(K,i,j, -acb(arb(lam[i][0]),arb(lam[i][1])),Y[i,j])
    # V_iâ‰ 0 makes zero complex-power injection equivalent to zero complex current.
    zz=acb_mat([[Y[i,j] for j in allzero] for i in allzero])
    zr=acb_mat([[Y[i,j] for j in keep] for i in allzero])
    M=-zz.solve(zr)
    assert all(M[i,j].is_finite() for i in range(M.nrows()) for j in range(M.ncols()))
    T=acb_mat(n,len(keep))
    for k,i in enumerate(keep):
        T[i,k]=1
    for k,i in enumerate(allzero):
        for j in range(len(keep)):
            T[i,j]=M[k,j]
    H=T.conjugate().transpose()*((K+K.conjugate().transpose())/2)*T
    witness=json.loads((HERE/'diagonal.json').read_text())
    weights=[exact(x) for x in witness['voltage_coefficients']]
    assert len(weights)==len(keep)
    B=H*arb(scale)
    for j,w in enumerate(weights):
        B[j,j]-=w
    pv=lower_diagonal(B,arb(0))
    bound=scale*const+sum(min(w*bb[i][12]**2,w*bb[i][11]**2) for i,w in zip(keep,weights))
    assert bound==exact(witness['cost_lower'])
    outer=json.loads((INPUT/'endpoints.json').read_text())
    upper=exact(outer['upper_rational'])
    assert bound>exact('36242.4') and upper<exact('36242.5') and bound<upper
    print('Exact lower:', bound)
    print('Outward lower, nine decimal places:', int((bound*10**9).floor()), '/ 1000000000')
    print('Retained buses:',len(keep),'eliminated:',[int(bb[i][0]) for i in allzero])
    print('Minimum interval LDL pivot (decimal for inspection):',pv)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with normal Python so assertions remain enabled.')
    main()
