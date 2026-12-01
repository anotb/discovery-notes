"""Check the IEEE 118 API lower bound with exact rational arithmetic."""
import itertools
import json
from pathlib import Path
import sys

from flint import fmpq as Q, fmpq_mat as Matrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from verify_lower import build_lagrangian, decimal_rational, eliminate_zero_current, ensure, read_case


def add_current_square(H, real_current, imag_current, weight):
    support = [k for k, (r, i) in enumerate(zip(real_current, imag_current)) if r or i]
    for a in support:
        for b in support:
            H[a, b] += weight * (real_current[a]*real_current[b] + imag_current[a]*imag_current[b])


def generator_minimum(gen, cost, base, objective_scale, pl, ql):
    a, b = cost[4]/objective_scale, cost[5]/objective_scale + pl/base
    points = [gen[9], gen[8]]
    if a > 0 and gen[9] <= -b/(2*a) <= gen[8]:
        points.append(-b/(2*a))
    return (min(a*p*p+b*p for p in points) + cost[6]/objective_scale
            + min(ql*gen[4]/base, ql*gen[3]/base))


def add_generator_current_envelopes(H, G, B, constant, base, buses, gens, costs, witness):
    den = witness["denominator"]
    n = len(buses)
    ids = {int(b[0]): k for k, b in enumerate(buses)}
    offsets = [[Q(0), Q(0)] for _ in buses]
    for i, slopes, integer in witness["variable_current"]:
        ensure(type(i) is int and 0 <= i < n and len(slopes) == 3, "Invalid generator envelope")
        mu = Q(integer, den)
        ensure(mu >= 0, "Negative generator-envelope weight")
        a, b, c = (Q(z, den) for z in slopes)
        row = buses[i]
        family = [g for g in gens if g[0] == row[0]]
        ensure(family, "Generator envelope assigned to a bus without a generator")
        pmin = (sum(g[9] for g in family) - row[2])/base
        pmax = (sum(g[8] for g in family) - row[2])/base
        qmin = (sum(g[4] for g in family) - row[3])/base
        qmax = (sum(g[3] for g in family) - row[3])/base
        corners = itertools.product((pmin,pmax), (qmin,qmax), (row[12]**2,row[11]**2))
        # The perspective (P²+Q²)/w is convex for w>0. An affine function
        # which dominates every corner therefore dominates the whole box.
        offset = max((p*p+q*q)/v - a*p - b*q - c*v for p,q,v in corners)
        re = [G[i,j] for j in range(n)] + [-B[i,j] for j in range(n)]
        im = [B[i,j] for j in range(n)] + [G[i,j] for j in range(n)]
        add_current_square(H, re, im, mu)
        H[i,i] -= mu*c
        H[n+i,n+i] -= mu*c
        constant += mu*((a*row[2]+b*row[3])/base-offset)
        offsets[i][0] -= mu*a
        offsets[i][1] -= mu*b
    for gen, cost in zip(gens, costs, strict=True):
        i = ids[int(gen[0])]
        pl, ql = (Q(x, den) for x in witness["balance"][i])
        scale = witness["objective_scale"]
        original = generator_minimum(gen, cost, base, scale, pl, ql)
        tightened = generator_minimum(gen, cost, base, scale, pl+offsets[i][0], ql+offsets[i][1])
        constant += tightened - original
    return constant


def add_branch_current_envelopes(H, constant, base, buses, branches, witness):
    n = len(buses)
    ids = {int(b[0]): k for k, b in enumerate(buses)}
    for line, b in enumerate(branches):
        i,j = ids[int(b[0])], ids[int(b[1])]
        ensure(b[9] == 0, "This certificate expects zero phase shifts")
        tap = b[8] or Q(1)
        square = b[2]**2+b[3]**2
        g, s = b[2]/square, -b[3]/square
        transfer = (-g/tap,-s/tap)
        ends = ((i,j,(g/tap**2,(s+b[4]/2)/tap**2)), (j,i,(g,s+b[4]/2)))
        for side, (terminal, other, diagonal) in enumerate(ends):
            mu = Q(witness["line_current"][side][line],witness["denominator"])
            ensure(mu >= 0, "Negative branch-envelope weight")
            # I_terminal = y_aa V_terminal + y_az V_other; both charging and
            # real tap corrections are included independently on the two ends.
            re,im = [Q(0)]*(2*n),[Q(0)]*(2*n)
            for k,(r,c) in ((terminal,diagonal),(other,transfer)):
                re[k],re[n+k] = r,-c
                im[k],im[n+k] = c,r
            add_current_square(H, re, im, mu)
            low,high = buses[terminal][12]**2,buses[terminal][11]**2
            slope = (b[5]/base)**2/(low*high)
            H[terminal,terminal] += mu*slope
            H[n+terminal,n+terminal] += mu*slope
            constant -= mu*slope*(low+high)
    return constant


def add_cross_bus_envelopes(H,G,B,constant,base,buses,gens,branches,witness):
    """Check McCormick envelopes of D V_i² = W_ij at fixed-power buses."""
    n = len(buses)
    d = witness["denominator"]
    ids = {int(b[0]): i for i,b in enumerate(buses)}
    edges={tuple(sorted([ids[int(b[0])],ids[int(b[1])]])) for b in branches}
    ensure(all(-30 <= b[11] <= b[12] <= 30 for b in branches), "Unsupported angle range")
    low_cos,high_cos=Q(866025403784,10**12),Q(866025403785,10**12)
    ensure(low_cos**2 <= Q(3,4) <= high_cos**2, "Invalid 30-degree cosine interval")

    def term(i,j,coef):
        if i == j:
            H[i,i] += coef
        else:
            H[i,j] += coef/2
            H[j,i] += coef/2

    def w(i,j,real,imag):
        term(i,j,real)
        term(i+n,j+n,real)
        term(i+n,j,imag)
        term(i,j+n,-imag)

    for i,j,kind,tag,integer in witness["cross_cuts"]:
        mu=Q(integer,d)
        ensure(mu >= 0 and (min(i,j),max(i,j)) in edges,
               "Invalid cross-bus multiplier or pair")
        ensure(all(g[0]!=buses[i][0] or not any(g[k] for k in (3,4,8,9)) for g in gens),
               "Injection varies at the reference bus")
        vmin,vmax = buses[i][12],buses[i][11]
        rmin,rmax = buses[j][12]/vmax,buses[j][11]/vmin
        x,y,dl,du=((1,0,rmin*low_cos,rmax),(0,1,-rmax/2,rmax/2),
                   (1,1,rmin*(low_cos-Q(1,2)),rmax*(high_cos+Q(1,2))),
                   (1,-1,rmin*(low_cos-Q(1,2)),rmax*(high_cos+Q(1,2))))[kind]
        ensure(0<=kind<4 and 0<=tag<4, "Invalid projection or envelope")
        va,db,sgn=((vmin**2,dl,1),(vmax**2,du,1),(vmax**2,dl,-1),(vmin**2,du,-1))[tag]
        weight=sgn*mu
        p,q=-buses[i][2]/base,-buses[i][3]/base
        norm=p*p+q*q
        ensure(norm>0,"Nonzero fixed apparent power required")
        for k in range(n):
            g,b=G[i,k],B[i,k]
            if g or b:
                cr=(g*p-b*q)/norm
                ci=(g*q+b*p)/norm
                w(k,j,weight*va*(x*cr+y*ci),weight*va*(y*cr-x*ci))
        w(i,i,weight*db,Q(0))
        w(i,j,-weight*x,-weight*y)
        constant-=weight*va*db
    return constant


def main():
    record = json.loads((HERE/"endpoints.json").read_text())
    witness = json.loads((HERE/"certificate.json").read_text())
    base, buses, gens, branches, costs = read_case(HERE, record)
    H,G,B,constant = build_lagrangian(base, buses, gens, branches, costs, witness)
    constant = add_generator_current_envelopes(H,G,B,constant,base,buses,gens,costs,witness)
    constant = add_branch_current_envelopes(H,constant,base,buses,branches,witness)
    constant = add_cross_bus_envelopes(H,G,B,constant,base,buses,gens,branches,witness)
    matrix,max_norm,zeros = eliminate_zero_current(H,G,B,buses,gens)
    ensure(matrix == matrix.transpose(), "Asymmetric reduced quadratic form")
    n = matrix.nrows()
    F = Matrix(n,n)
    den = witness["denominator"]
    for i,row in enumerate(witness["cholesky_lower"]):
        ensure(len(row)==i+1, "Malformed factor row")
        for j,integer in enumerate(row):
            F[i,j]=Q(integer,den)
    shift=Q(witness["psd_shift_numerator"],den)
    ensure(shift>=0, "Negative diagonal shift")
    E=matrix-F*F.transpose()
    for i in range(n):
        E[i,i]+=shift
    error=max(sum(abs(E[i,j]) for j in range(n)) for i in range(n))
    lower=(constant-(shift+error)*max_norm)*witness["objective_scale"]
    ensure(lower==Q(record["lower_rational"]), "Lower certificate does not match the recorded fraction")
    ensure(lower>=decimal_rational(record["lower_outward"]), "Displayed lower rounded inward")
    print(f"Accepted the exact lower bound on {len(buses)} buses ({zeros} eliminated).")
    print(f"Global optimum >= {record['lower_outward']} USD/h.")


if __name__=="__main__":
    main()
